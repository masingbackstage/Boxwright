// Speaker preset JSON for the breakup fit: the presets/speakers format, a bare SpeakerPreset object written and read
// through the to_json/from_json of config/json.hpp (the same serialisation as the rest of the core).
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "boxwright/config/json.hpp"
#include "boxwright/fit/fit.hpp"

namespace bw::fit {

SpeakerPreset readSpeakerJson(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error(path + ": cannot open the speaker preset");
    std::ostringstream text;
    text << in.rdbuf();

    nlohmann::json j;
    try {
        j = nlohmann::json::parse(text.str());
    } catch (const nlohmann::json::parse_error& e) {
        throw std::runtime_error(path + ": not valid JSON (" + e.what() + ")");
    }
    SpeakerPreset sp;
    try {
        sp = j.get<SpeakerPreset>();
    } catch (const std::exception& e) {
        throw std::runtime_error(path + ": not a speaker preset (" + e.what() + ")");
    }
    // Physical checks the fit depends on (MODEL §2.1): the motor, the free-air mass, the compliance and the area.
    if (!(sp.Bl > 0.0) || !(sp.Mms > 0.0) || !(sp.Cms > 0.0) || !(sp.Sd > 0.0) || !(sp.Re > 0.0))
        throw std::runtime_error(path + ": the preset needs positive Re, Bl, Mms, Cms and Sd");
    return sp;
}

void writeSpeakerJson(const SpeakerPreset& sp, const std::string& path) {
    const nlohmann::json j = sp;
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error(path + ": cannot write the speaker preset");
    out << j.dump(2) << '\n';
    out.flush();
    if (!out) throw std::runtime_error(path + ": writing the speaker preset failed");
}

} // namespace bw::fit
