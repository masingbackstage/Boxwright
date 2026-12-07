#pragma once
// The physics behind an IR (ARCHITECTURE.md §4.2). The worker owns one generator, and the export thread another, so no
// engine instance is ever shared. Tests replace the physics with a stub through this interface.
#include <memory>

#include "boxwright/config/cabinet_config.hpp"
#include "boxwright/engine.hpp"

namespace bw::plugin {

class IrGenerator {
public:
    virtual ~IrGenerator() = default;
    // Deterministic: the same config and spec give the same IR bits (bw::IrEngine contract).
    virtual bw::IrResult generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) = 0;
};

// The physics core behind the interface (EngineGenerator.cpp).
std::unique_ptr<IrGenerator> makeEngineGenerator();

}  // namespace bw::plugin
