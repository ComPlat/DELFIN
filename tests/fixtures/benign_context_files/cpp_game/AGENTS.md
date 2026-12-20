# AGENTS.md — voxel-forge

C++20 voxel engine, CMake, SDL3. Windows/Linux; clang-format enforced.

## Build
```bash
cmake -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j
ctest --test-dir build
```

## Rules
- Exceptions are disabled in the runtime library (`-fno-exceptions`);
  use `std::expected` for fallible calls.
- Hot loops: no virtual dispatch per voxel; use the SoA layouts in
  `src/world/chunk.hpp`.
- All assets load through `AssetRegistry`; no direct file reads outside it.
- New shaders go in `assets/shaders/` and get registered in `shader_list`.

## Testing
- Unit tests: Catch2, target `forge_tests`.
- `./scripts/render_golden.sh` compares frames against the golden images
  in `tests/golden/`; run it after touching the renderer.
