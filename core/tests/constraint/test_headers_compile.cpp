// Every public header must compile on its own (include-what-you-use check).
#include "boxwright/cavity/cavity.hpp"
#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/config/json.hpp"
#include "boxwright/config/layouts.hpp"
#include "boxwright/config/presets.hpp"
#include "boxwright/driver/driver.hpp"
#include "boxwright/engine.hpp"
#include "boxwright/io/wav.hpp"
#include "boxwright/math/fft.hpp"
#include "boxwright/math/grid.hpp"
#include "boxwright/math/linalg.hpp"
#include "boxwright/mic/mic.hpp"
#include "boxwright/physics/air.hpp"
#include "boxwright/physics/constants.hpp"
#include "boxwright/physics/materials.hpp"
#include "boxwright/radiation/diffraction.hpp"
#include "boxwright/radiation/radiation.hpp"
#include "boxwright/structure/structure.hpp"
#include "boxwright/synth/synth.hpp"
#include "boxwright/waveguide/waveguide.hpp"
#include <catch2/catch_test_macros.hpp>

TEST_CASE("public headers compile", "[constraint]") { SUCCEED(); }
