# AGENTS.md — sensorfw

C firmware for the ESP32 sensor board. Toolchain: PlatformIO.

## Build
- `pio run -e esp32dev` — debug build.
- `pio run -e esp32dev -t upload` — flash over USB (a maintainer does this;
  CI never flashes hardware).
- `pio test -e native` — unit tests for pure logic on the host.

## Code rules
- C11, no dynamic allocation after `app_main()` returns.
- All interrupt handlers are declared IRAM_ATTR and keep allocations out:
  use the static pools in `src/pool.c`.
- Logging goes through `LOGx()` macros only; no raw printf.
- Every public function in `src/drivers/` documents the pin mapping it
  assumes in its header comment.

## Tests
Host tests cover the parsing and state machines; radio and sensor drivers
are tested on hardware by the nightly lab run.
