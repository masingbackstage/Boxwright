// Counting replacements for the global allocation functions, all variants. Counting is per thread (thread_local)
// and only while a CountingScope is alive on that thread, so Catch2 and the rest of the binary are unaffected.
#include "rt_alloc_hooks.hpp"

#include <cstdint>
#include <cstdlib>
#include <new>

namespace {

thread_local bool tlCounting = false;
thread_local std::size_t tlAllocs = 0;
thread_local std::size_t tlFrees = 0;

void* allocateOrThrow(std::size_t size) {
    if (tlCounting) ++tlAllocs;
    void* p = std::malloc(size == 0 ? 1 : size);
    if (p == nullptr) throw std::bad_alloc();
    return p;
}

void* allocateNoThrow(std::size_t size) noexcept {
    if (tlCounting) ++tlAllocs;
    return std::malloc(size == 0 ? 1 : size);
}

// Over-aligned blocks: allocate extra room, align inside it, and keep the original pointer just before the
// returned block so the matching aligned delete can free it.
void* allocateAligned(std::size_t size, std::size_t alignment) noexcept {
    if (tlCounting) ++tlAllocs;
    const std::size_t align = alignment < sizeof(void*) ? sizeof(void*) : alignment;
    void* raw = std::malloc(size + align + sizeof(void*));
    if (raw == nullptr) return nullptr;
    const std::uintptr_t base = reinterpret_cast<std::uintptr_t>(raw) + sizeof(void*);
    const std::uintptr_t aligned = (base + align - 1) & ~static_cast<std::uintptr_t>(align - 1);
    void* p = reinterpret_cast<void*>(aligned);
    reinterpret_cast<void**>(p)[-1] = raw;
    return p;
}

void* allocateAlignedOrThrow(std::size_t size, std::size_t alignment) {
    void* p = allocateAligned(size, alignment);
    if (p == nullptr) throw std::bad_alloc();
    return p;
}

void freeCounted(void* p) noexcept {
    if (p == nullptr) return;
    if (tlCounting) ++tlFrees;
    std::free(p);
}

void freeAligned(void* p) noexcept {
    if (p == nullptr) return;
    if (tlCounting) ++tlFrees;
    std::free(reinterpret_cast<void**>(p)[-1]);
}

} // namespace

namespace bw::dsp::testing {

CountingScope::CountingScope() noexcept : previous_(tlCounting) {
    tlAllocs = 0;
    tlFrees = 0;
    tlCounting = true;
}

CountingScope::~CountingScope() {
    tlCounting = previous_;
}

AllocCounts CountingScope::counts() const noexcept {
    return AllocCounts{tlAllocs, tlFrees};
}

} // namespace bw::dsp::testing

// ---- global replacements: every standard variant ----

void* operator new(std::size_t size) { return allocateOrThrow(size); }
void* operator new[](std::size_t size) { return allocateOrThrow(size); }
void* operator new(std::size_t size, const std::nothrow_t&) noexcept { return allocateNoThrow(size); }
void* operator new[](std::size_t size, const std::nothrow_t&) noexcept { return allocateNoThrow(size); }

void* operator new(std::size_t size, std::align_val_t align) {
    return allocateAlignedOrThrow(size, static_cast<std::size_t>(align));
}
void* operator new[](std::size_t size, std::align_val_t align) {
    return allocateAlignedOrThrow(size, static_cast<std::size_t>(align));
}
void* operator new(std::size_t size, std::align_val_t align, const std::nothrow_t&) noexcept {
    return allocateAligned(size, static_cast<std::size_t>(align));
}
void* operator new[](std::size_t size, std::align_val_t align, const std::nothrow_t&) noexcept {
    return allocateAligned(size, static_cast<std::size_t>(align));
}

void operator delete(void* p) noexcept { freeCounted(p); }
void operator delete[](void* p) noexcept { freeCounted(p); }
void operator delete(void* p, std::size_t) noexcept { freeCounted(p); }
void operator delete[](void* p, std::size_t) noexcept { freeCounted(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { freeCounted(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { freeCounted(p); }

void operator delete(void* p, std::align_val_t) noexcept { freeAligned(p); }
void operator delete[](void* p, std::align_val_t) noexcept { freeAligned(p); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept { freeAligned(p); }
void operator delete[](void* p, std::size_t, std::align_val_t) noexcept { freeAligned(p); }
void operator delete(void* p, std::align_val_t, const std::nothrow_t&) noexcept { freeAligned(p); }
void operator delete[](void* p, std::align_val_t, const std::nothrow_t&) noexcept { freeAligned(p); }
