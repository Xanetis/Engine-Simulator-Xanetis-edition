# Third-party notices

This repository is a fork of Engine Simulator. The license of this edition is in [LICENSE](LICENSE) (MIT,
original copyright by AngeTheGreat plus a copyright line for the Xanetis edition changes). Components below
keep their own licenses; their license files stay where the upstream projects put them.

## Engine Simulator and its libraries (MIT, © Ange Yaghi / AngeTheGreat)

| Component | Where | Source |
|---|---|---|
| Engine Simulator (incl. `es/` script library, `es/sound-library/` impulse responses, `assets/` examples) | repository root | https://github.com/ange-yaghi/engine-sim |
| delta-studio (graphics, window, audio, input) | `dependencies/submodules/delta-studio` (submodule, patched fork) | https://github.com/ange-yaghi/delta-studio |
| piranha (`.mr` script compiler) | `dependencies/submodules/piranha` (submodule, patched fork) | https://github.com/ange-yaghi/piranha |
| simple-2d-constraint-solver | `dependencies/submodules/simple-2d-constraint-solver` (submodule) | https://github.com/ange-yaghi/simple-2d-constraint-solver |
| csv-io | `dependencies/submodules/csv-io` (submodule) | https://github.com/ange-yaghi/csv-io |
| direct-to-video (optional video capture, off by default; no license file upstream) | `dependencies/submodules/direct-to-video` (submodule, not modified) | https://github.com/ange-yaghi/direct-to-video |

The two patched forks contain small build/compatibility fixes (Boost 1.85+, injected keyboard input) and
otherwise the upstream code.

## Bundled inside the components above

| Component | Where | License |
|---|---|---|
| Discord RPC | `dependencies/discord` | MIT, © 2017 Discord, Inc. (see `dependencies/discord/LICENSE`) |
| Josefin Sans font | `delta-studio/engines/basic/fonts/josefin-sans` | SIL Open Font License 1.1 (file in that folder) |
| Roboto font | `delta-studio/engines/basic/fonts/roboto` | Apache License 2.0 (file in that folder) |
| Silkscreen font | `delta-studio/engines/basic/fonts/Silkscreen` | Jason Kottke's Silkscreen license (file in that folder) |
| stb | `delta-studio/dependencies/libraries/stb` | public domain / MIT (in the headers) |
| DirectX headers and import libraries (D3DX, DXGI, DirectSound) | `delta-studio/dependencies/libraries` | Microsoft DirectX SDK terms |
| Vulkan SDK headers and libraries | `delta-studio/dependencies/libraries/vulkan` | Khronos / LunarG SDK licenses (Apache 2.0, MIT and others) |
| FlexLexer.h | `piranha/dependencies/libraries/flex` | BSD-style, © 1993 The Regents of the University of California (in the header) |

## Needed to build or run, not included

| Component | License |
|---|---|
| SDL2, SDL2_image | zlib |
| Boost.Filesystem | Boost Software License 1.0 |
| libpng, zlib (with SDL2_image) | libpng / zlib licenses |
| win_flex_bison (build tool) | GPL tools; the generated parser/scanner code is not covered by the GPL |
| D3DX10d_43.dll (from an official Engine Simulator release / Microsoft DirectX runtime) | Microsoft DirectX redistributable terms |
