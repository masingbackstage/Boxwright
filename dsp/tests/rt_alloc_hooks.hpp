#pragma once
// Allocation counting for the real-time tests. The test binary replaces the global operator new/delete
// (rt_alloc_hooks.cpp); the replacements only count calls made by a thread inside a CountingScope.
#include <cstddef>

namespace bw::dsp::testing {

struct AllocCounts {
    std::size_t allocations = 0;
    std::size_t frees = 0;
};

// While alive, counts the global allocation and deallocation calls made by the calling thread. Counters start at
// zero when the scope is created. Scopes do not nest.
class CountingScope {
public:
    CountingScope() noexcept;
    ~CountingScope();
    CountingScope(const CountingScope&) = delete;
    CountingScope& operator=(const CountingScope&) = delete;

    AllocCounts counts() const noexcept;

private:
    bool previous_;
};

} // namespace bw::dsp::testing
