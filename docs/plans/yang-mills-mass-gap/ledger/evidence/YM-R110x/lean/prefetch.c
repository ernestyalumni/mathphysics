/* LD_PRELOAD shim. Lean maps every imported object file (26,000 files) and touches some pages of each.
   1. File mappings are read page by page: the default read-around of the kernel (128 KiB per page fault) loads nearly
      the whole files and exceeds the memory limit.
   2. The pages that earlier Lean processes used (index written by watch.c) are requested in advance, so that the disk
      serves them in parallel and not one after the other.
   The shim calls only madvise and readahead: it cannot change what Lean reads. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <fcntl.h>
#include <stdint.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
typedef struct { uint64_t ino, first, n; } File;
typedef struct { uint32_t page, n; } Range;
typedef void *(*fn)(void *, size_t, int, int, int, off_t);
static fn real; static const char *base; static uint32_t nf; static size_t size;
__attribute__((constructor)) static void init(void) {
  real = (fn)dlsym(RTLD_NEXT, "mmap");
  int fd = open("/own/pages.idx", O_RDONLY | O_CLOEXEC); struct stat s;
  if (fd < 0) return;
  if (real && !fstat(fd, &s) && s.st_size >= 8) {
    const char *b = real(0, s.st_size, PROT_READ, MAP_PRIVATE | MAP_POPULATE, fd, 0);
    if (b != MAP_FAILED && !memcmp(b, "PFI1", 4)) { memcpy(&nf, b + 4, 4); size = s.st_size; if (8 + (uint64_t)nf * sizeof(File) <= size) base = b; }
  }
  close(fd);
}
static void ahead(int fd) {
  struct stat s; if (!base || fstat(fd, &s)) return;
  uint32_t lo = 0, hi = nf; File e;
  while (lo < hi) { uint32_t m = (lo + hi) / 2; memcpy(&e, base + 8 + (size_t)m * sizeof e, sizeof e); if (e.ino < s.st_ino) lo = m + 1; else hi = m; }
  if (lo == nf) return;
  memcpy(&e, base + 8 + (size_t)lo * sizeof e, sizeof e); if (e.ino != s.st_ino) return;
  size_t at = 8 + (size_t)nf * sizeof e + e.first * sizeof(Range); if (at + e.n * sizeof(Range) > size) return;
  for (uint64_t k = 0; k < e.n; k++) { Range r; memcpy(&r, base + at + k * sizeof r, sizeof r); if ((off_t)r.page * 4096 < s.st_size) readahead(fd, (off_t)r.page * 4096, (size_t)r.n * 4096); }
}
static void *go(void *a, size_t l, int p, int f, int fd, off_t o) {
  if (!real) real = (fn)dlsym(RTLD_NEXT, "mmap");
  void *r = real(a, l, p, f, fd, o);
  if (r != MAP_FAILED && fd >= 0 && !(p & PROT_EXEC)) { madvise(r, l, MADV_RANDOM); if (o == 0 && l >= 4096) ahead(fd); }
  return r;
}
void *mmap(void *a, size_t l, int p, int f, int fd, off_t o) { return go(a, l, p, f, fd, o); }
void *mmap64(void *a, size_t l, int p, int f, int fd, off_t o) { return go(a, l, p, f, fd, o); }
