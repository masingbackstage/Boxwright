// Constraint test 7b (MODEL §16), negative half: this probe is linked ONLY against the synth target and
// references a configuration/geometry symbol. It must FAIL to link: synth cannot reach geometry or
// configuration code (CMake target layering, ARCHITECTURE.md §2). ctest runs the build with WILL_FAIL.
#include "boxwright/config/presets.hpp"

int main() {
    const bw::CabinetConfig c = bw::presets::defaultConfig();
    return c.cabinet.width > 0.0 ? 0 : 1;
}
