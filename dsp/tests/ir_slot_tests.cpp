// IrSlot: argument checks, geometry, the caller's tag and the live count used by the leak tests (ARCHITECTURE.md §4.3).
#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "boxwright/dsp/convolver.hpp"
#include "test_support.hpp"

namespace {

using bw::dsp::IrSlot;
using bw::dsp::detail::liveIrSlots;
namespace t = bw::dsp::testing;

static_assert(!std::is_copy_constructible_v<IrSlot>, "an IrSlot owns its implementation and cannot be copied");
static_assert(!std::is_copy_assignable_v<IrSlot>, "an IrSlot owns its implementation and cannot be copied");

} // namespace

TEST_CASE("IrSlot rejects invalid arguments", "[dsp][ir_slot]") {
    const std::vector<float> ir = t::noise(64, 1);
    CHECK_THROWS_AS(IrSlot(nullptr, 64, 128), std::invalid_argument);
    CHECK_THROWS_AS(IrSlot(ir.data(), 0, 128), std::invalid_argument);
    CHECK_THROWS_AS(IrSlot(ir.data(), 64, 0), std::invalid_argument);
    CHECK_THROWS_AS(IrSlot(ir.data(), 64, 8), std::invalid_argument);    // below 16
    CHECK_THROWS_AS(IrSlot(ir.data(), 64, 96), std::invalid_argument);   // not a power of two
}

TEST_CASE("IrSlot reports its geometry and carries a caller tag", "[dsp][ir_slot]") {
    const std::vector<float> ir = t::noise(300, 2);
    IrSlot slot(ir.data(), ir.size(), 64);
    CHECK(slot.length() == 300);
    CHECK(slot.partitionSize() == 64);
    CHECK(slot.tag == 0);
    slot.tag = 0x1234567890ABCDEFull;
    CHECK(slot.tag == 0x1234567890ABCDEFull);

    IrSlot defaults(ir.data(), 1);
    CHECK(defaults.length() == 1);
    CHECK(defaults.partitionSize() == 128);
}

TEST_CASE("IrSlot live count follows construction and destruction", "[dsp][ir_slot]") {
    const std::vector<float> ir = t::noise(16, 3);
    const std::size_t base = liveIrSlots();
    {
        IrSlot a(ir.data(), ir.size());
        IrSlot b(ir.data(), ir.size(), 32);
        CHECK(liveIrSlots() == base + 2);
        CHECK_THROWS_AS(IrSlot(ir.data(), ir.size(), 3), std::invalid_argument);
        CHECK(liveIrSlots() == base + 2);   // a refused slot is not counted
    }
    CHECK(liveIrSlots() == base);
}
