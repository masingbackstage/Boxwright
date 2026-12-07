// EngineGenerator.cpp: the IrGenerator that runs the physics core (bw::IrEngine). Each instance owns its engine.
#include "IrGenerator.hpp"

namespace bw::plugin {
namespace {

class EngineGenerator final : public IrGenerator {
public:
    bw::IrResult generate(const bw::CabinetConfig& config, const bw::RenderSpec& spec) override {
        return engine_.generate(config, spec);
    }

private:
    bw::IrEngine engine_;
};

}  // namespace

std::unique_ptr<IrGenerator> makeEngineGenerator() {
    return std::make_unique<EngineGenerator>();
}

}  // namespace bw::plugin
