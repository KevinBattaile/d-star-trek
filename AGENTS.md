# d*TREK Modernization Rules

- Target C++17 with CMake (`BUILD_GUI` defaults to `OFF` so `DTDISPLAY` / Motif does not block core CLI builds).
- Preserve core crystallography algorithms (`Cfind`, `Cindex`, `Cintegrate`, `Cscale`, `Cranker`) and header tag semantics (`Cimage_header`) unless required for thread safety or in-memory/HDF5/Eiger stream ingestion.
- Replace legacy `PTypes` (`pt::*`) usage with standard C++17 (`std::thread`, `std::mutex`, `std::string`, `std::vector`) or ZeroMQ (`cppzmq`) where appropriate.
- Keep build artifacts (`build/`, out-of-tree dirs) ignored and out of tracked source files.
- Always inspect changes and verify builds with `cmake` and `ctest` / sample CLI runs before declaring a step complete.
