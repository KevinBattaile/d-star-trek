# d*TREK

d*TREK is a suite of C++ classes and programs that is used to process X-ray diffraction data from area detectors. It supports processing of data from multiple detector types (imaging plates, CCDs and pixel arrays) and from multiple vendors (Rigaku, Mar, Dectris, Bruker and ADSC to name a few).

Development of d\*TREK begin in 1994 with a DOE grant (written by Jim Pflugrath and Ed Westbrook) to support the APS-1 CCD detector at the APS. In the years since, development of d\*TREK has been funded by Rigaku.

Please note that d\*TREK is not thread safe.

Also, note that because of licensing issues, the open source version of d\*TREK contains neither the Reqab absorption correction nor the absorption correction written by Higashi. It also does not make any use of collision file information during the strategy generation. Finally, this version does not require a license for operation.



# d*TREK (C++17 / CMake Modernization)

Modernized C++17 and CMake build of **d*TREK** for macromolecular crystallography data processing, including native `miniCBF` and Dectris Eiger (`*_master.h5` and ZeroMQ stream) support, thread-safety fixes, and multi-threaded streaming spot-finding (`dtfind` / `dtstream`) and ranking (`dtranker` / `dtstream`).

## What Changed in This Build

* **Build System:** Out-of-tree CMake (`C++17`, `LANGUAGES C CXX`) with `BUILD_GUI=OFF` and `ENABLE_CBF=OFF` by default (`BUILD_TESTING=ON`).
* **Removed Legacy Dependencies:** `PTypes` (`-lptypes` / `PTYPESHOME`), `xerces-c` (`-lxerces-c`), and X11/Motif in the default headless build are no longer required.
* **Detector & Stream Support:** Built-in `miniCBF` (`byte_offset`) reader, optional `CBFlib` (`-DENABLE_CBF=ON`), Eiger `*_master.h5` frame access (with Bitshuffle-LZ4 / LZ4 decompression), and an Eiger Simplon ZeroMQ (`ZMQ_PULL`) consumer (`dheader-1.0` / `dimage-1.0` / `dseries_end-1.0`).
* **Multi-Threading & Isolation:** `thread_local` overrides/scratch state, mutex-guarded shared structures, bounded producer-consumer streaming queue, and isolated per-run working directories/prefixes for concurrent `dtranker` runs.

---

## Installation

### 1. Create and Activate the `dtrek-dev` Environment

Create a dedicated Conda/Mamba environment (such as `dtrek-dev`) with `cmake`, a C++17 compiler toolchain (or system `g++` + `cmake` via `dnf`), and optional libraries for HDF5, LZ4, ZeroMQ, and CBFlib:

```bash
mamba create -n dtrek-dev -c conda-forge \
  cmake compilers hdf5 lz4-c bitshuffle \
  cppzmq zeromq nlohmann_json cbflib
conda activate dtrek-dev
```

*(If you only need the minimal headless build without HDF5/ZMQ/CBFlib, CMake will still build core CLI targets and built-in `miniCBF` support.)*

### 2. Configure, Build, Test, and Install

Build out-of-tree in `build/` (automatically picking up `$CONDA_PREFIX` when active and setting install `RPATH` so installed binaries resolve internal and Conda shared libraries without `LD_LIBRARY_PATH`):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
  -DENABLE_CBF=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Install all CLI executables (`dtintegrate`, `dtstream`, `dtfind`, `dtscaleaverage`, etc.), static libraries, `dtplot.py`, and runtime files into any prefix (for example `$CONDA_PREFIX` or `/usr/local`):

```bash
cmake --install build --prefix "$CONDA_PREFIX"
# or into a custom prefix:
# cmake --install build --prefix /opt/dtrek
```

After installing into `$CONDA_PREFIX` (or adding `<prefix>/bin` to `PATH`), all d*TREK CLI tools and `dtplot.py` can be invoked directly by name.

---

## Usage

### A. Classic File-Based Sweep Pipeline

Run sequentially in a dedicated working directory so intermediate `.head` and `.ref` files stay clean:

```bash
conda activate dtrek-dev
mkdir -p work && cd work

# 1. Extract initial header from first image (supports CBF, Eiger *_master.h5, etc.)
dtextractheader ../data/scan_0001.cbf dtcell.head

# 2. Find spots, index, and refine
dtfind dtcell.head
dtindex dtcell.head
dtrefine dtcell.head

# 3. Integrate 3D reflections (use --jobs N for chunk-parallel integration across CPU cores)
dtintegrate dtrefine.head -profit 50 7 --jobs 4 --diag-tsv integrate_diag.tsv

# 4. Scale and average reflections
dtscaleaverage dtprofit.ref

# 5. Plot integration/scaling diagnostics (interactive HTML/JS report + optional Matplotlib PNG/PDF)
dtplot.py integrate_diag.tsv dtscaleaverage.log --html report.html
```

*(Check `-help` on any binary for exact option syntax and output filenames. Use `--quiet-chunks` with `dtintegrate --jobs N` to suppress full per-chunk log replay.)*

### B. Live Eiger ZeroMQ Streaming (`dtstream`, `dtfind`, `dtranker`)

`dtstream` pulls `dheader-1.0` / `dimage-1.0` / `dseries_end-1.0` messages over ZeroMQ and processes frames in memory across worker threads without writing raw image files to disk.

**Live spot-per-frame stream (`spot` mode):**

```bash
./build/DTTREK/dtstream \
  --endpoint tcp://127.0.0.1:9999 \
  --mode spot \
  --threads 4 \
  --queue-size 16 \
  --format jsonl
```

**Live raster / grid scan ranking (`rank` mode):**

```bash
./build/DTTREK/dtstream \
  --endpoint tcp://127.0.0.1:9999 \
  --mode rank \
  --threads 4 \
  --queue-size 32 \
  --format tsv \
  --output raster_scores.tsv
```

You can also pass `--stream-zmq <endpoint>` directly to `dtfind` (defaults to `spot` mode) or `dtranker` (defaults to `rank` mode).

### C. Concurrent Isolated `dtranker` Runs

When running multiple `dtranker` evaluations concurrently (such as grid tiles or wedges), scope each invocation with its own working directory and run prefix so intermediate files and environment overrides do not collide:

```bash
./build/DTTREK/dtranker \
  workdir=run_01 prefix=tile01_ <other dtranker args>
```
