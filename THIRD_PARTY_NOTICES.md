# Third-Party Notices for kd-fastp (WhippetQC)

`kd-fastp` (`WhippetQC 0.1.0rc1`) is a derivative of upstream `OpenGene/fastp` (`v1.4.0`, commit `ee125a52fddae9d8189e13cd8a33ad04988a1351`), licensed under the MIT License.

## Upstream Project

- **Project**: `OpenGene/fastp` (`https://github.com/OpenGene/fastp`)
- **Pinned release**: `v1.4.0` (`ee125a52fddae9d8189e13cd8a33ad04988a1351`)
- **License**: MIT License (preserved verbatim in `LICENSE`)
- **Copyright**: `Copyright (c) 2016 OpenGene - Open Source Genetics Toolbox` and `Copyright (c) 2021 Shifu Chen <chen@haplox.com>`

## Bundled Headers and Source Components

- **`src/cmdline.h`**: Bundled command-line parser header from upstream `OpenGene/fastp` (`BSD-3-Clause`, `Copyright (c) 2009, Hideyuki Tanaka`).

## Linked Libraries

- **`libdeflate`** (optional acceleration, enabled by default with `HAVE_LIBDEFLATE=1`): MIT License (`https://github.com/ebiggers/libdeflate`). Used for parallel BGZF block decompression, bounded single-member gzip decompression, and parallel gzip output compression.
- **`zlib`**: zlib License (`https://zlib.net/`). Always available as the streaming gzip decompression fallback and pure-zlib compression fallback (`HAVE_LIBDEFLATE=0` or `KD_FASTP_FORCE_ZLIB=1`).
- **System C/C++ runtime and POSIX threads (`libSystem` / `libc++` / `libstdc++` / `pthread`)**: Platform system libraries.

## Removed Hard Dependencies vs Upstream v1.4.0

- **`isa-l` (`intel/isa-l`)**: Not required and not linked by `kd-fastp`. Replaced with portable `libdeflate` + `zlib`.
- **`highway` (`google/highway`)**: Not required and not linked by default (`HAVE_HWY=0`). Replaced with portable native ARM64 NEON, baseline x86-64 SSE2, and scalar implementations in `src/simd.cpp`.
