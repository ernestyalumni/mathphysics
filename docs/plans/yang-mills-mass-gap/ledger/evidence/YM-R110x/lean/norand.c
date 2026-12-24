/* LD_PRELOAD shim: file mappings are read page by page. Lean maps every imported object file and touches a few pages of
   each; the default read-around of the kernel (128 KiB per page fault) loads nearly the whole files and exceeds the memory limit. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <sys/mman.h>
#include <sys/types.h>
typedef void *(*fn)(void *, size_t, int, int, int, off_t);
static void *go(void *a, size_t l, int p, int f, int fd, off_t o) {
  static fn real;
  if (!real) real = (fn)dlsym(RTLD_NEXT, "mmap");
  void *r = real(a, l, p, f, fd, o);
  if (r != MAP_FAILED && fd >= 0 && !(p & PROT_EXEC)) madvise(r, l, MADV_RANDOM);
  return r;
}
void *mmap(void *a, size_t l, int p, int f, int fd, off_t o) { return go(a, l, p, f, fd, o); }
void *mmap64(void *a, size_t l, int p, int f, int fd, off_t o) { return go(a, l, p, f, fd, o); }
