// Builds cuda/su2_update.cu, cuda/z2_enum.cu and cuda/block_influence.cu with nvcc only when the `cuda` feature is enabled. The default build
// stays std-only and needs no CUDA toolkit. The feature `na1` adds cuda/na1_window.cu: with nvcc if `cuda` is enabled
// too, otherwise with the host C++ compiler as serial code (used for CPU validation).

fn build_na1() {
    println!("cargo:rerun-if-changed=cuda/na1_window.cu");
    let out = std::env::var("OUT_DIR").unwrap();
    let obj = format!("{out}/na1_window.o");
    let gpu = std::env::var_os("CARGO_FEATURE_CUDA").is_some();
    let status = if gpu {
        let cuda = std::env::var("CUDA_HOME").unwrap_or_else(|_| "/usr/local/cuda".into());
        let arch = std::env::var("LG_CUDA_ARCH").unwrap_or_else(|_| "sm_86".into());
        std::process::Command::new(format!("{cuda}/bin/nvcc"))
            .args(["-O3", "-std=c++17", "-fmad=false", "-Xcompiler", "-fPIC", &format!("-arch={arch}"), "-c", "cuda/na1_window.cu", "-o", &obj])
            .status()
    } else {
        std::process::Command::new("g++")
            .args(["-O3", "-std=c++17", "-ffp-contract=off", "-fPIC", "-Wno-psabi", "-x", "c++", "-c", "cuda/na1_window.cu", "-o", &obj])
            .status()
    }
    .expect("failed to run the compiler for na1_window");
    assert!(status.success(), "na1_window did not compile");
    let archive = format!("{out}/libna1.a");
    let _ = std::fs::remove_file(&archive); // `ar` would keep members of an earlier build
    let status = std::process::Command::new("ar").args(["crs", &archive, &obj]).status().expect("ar");
    assert!(status.success(), "ar failed");
    println!("cargo:rustc-link-search=native={out}");
    println!("cargo:rustc-link-lib=static=na1");
    if gpu {
        let cuda = std::env::var("CUDA_HOME").unwrap_or_else(|_| "/usr/local/cuda".into());
        println!("cargo:rustc-link-search=native={cuda}/lib64");
        println!("cargo:rustc-link-lib=dylib=cudart");
    }
    println!("cargo:rustc-link-lib=dylib=stdc++");
}

fn main() {
    println!("cargo:rerun-if-changed=cuda/su2_update.cu");
    println!("cargo:rerun-if-changed=cuda/z2_enum.cu");
    println!("cargo:rerun-if-changed=cuda/block_influence.cu");
    println!("cargo:rerun-if-changed=cuda/su2_device.cuh");
    println!("cargo:rerun-if-changed=build.rs");
    if std::env::var_os("CARGO_FEATURE_NA1").is_some() {
        build_na1();
    }
    if std::env::var_os("CARGO_FEATURE_CUDA").is_none() {
        return;
    }
    let out = std::env::var("OUT_DIR").unwrap();
    let cuda = std::env::var("CUDA_HOME").unwrap_or_else(|_| "/usr/local/cuda".into());
    let arch = std::env::var("LG_CUDA_ARCH").unwrap_or_else(|_| "sm_86".into()); // RTX 3060
    let mut objs = Vec::new();
    for name in ["su2_update", "z2_enum", "block_influence"] {
        let obj = format!("{out}/{name}.o");
        let status = std::process::Command::new(format!("{cuda}/bin/nvcc"))
            .args(["-O3", "-fmad=false", "-Xcompiler", "-fPIC", &format!("-arch={arch}"), "-c", &format!("cuda/{name}.cu"), "-o", &obj])
            .status()
            .expect("failed to run nvcc");
        assert!(status.success(), "nvcc failed on {name}");
        objs.push(obj);
    }
    let mut ar = std::process::Command::new("ar");
    ar.args(["crs", &format!("{out}/liblg_cuda.a")]).args(&objs);
    let status = ar.status().expect("ar");
    assert!(status.success(), "ar failed");
    println!("cargo:rustc-link-search=native={out}");
    println!("cargo:rustc-link-lib=static=lg_cuda");
    println!("cargo:rustc-link-search=native={cuda}/lib64");
    println!("cargo:rustc-link-lib=dylib=cudart");
    println!("cargo:rustc-link-lib=dylib=stdc++");
}
