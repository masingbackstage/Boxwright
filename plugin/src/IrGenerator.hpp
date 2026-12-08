#pragma once
// The physics behind an IR (ARCHITECTURE.md §4.2). The worker owns one generator, and the export thread another, so no
// engine instance is ever shared. Tests replace the physics with a stub through this interface.
#include <atomic>
#include <memory>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/engine.hpp"

namespace bw::plugin {

class IrGenerator {
public:
    virtual ~IrGenerator() = default;
    // Deterministic: the same config and spec give the same IR bits (bw::IrEngine contract).
    virtual bw::IrResult generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) = 0;
    // While *flag is true, a running generate() may stop early by throwing bw::GenerationCancelled (bw::IrEngine::setCancelFlag).
    // The default ignores the flag: a generator that cannot stop early simply finishes.
    virtual void setCancelFlag(const std::atomic<bool>* flag) noexcept { (void)flag; }
};

// The physics core behind the interface (EngineGenerator.cpp).
std::unique_ptr<IrGenerator> makeEngineGenerator();

}  // namespace bw::plugin
