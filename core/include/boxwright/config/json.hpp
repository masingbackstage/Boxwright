#pragma once
// JSON (de)serialization of CabinetConfig and its parts. Versioned (schemaVersion) with a migration chain.
// Field names: camelCase identical to the C++ members; enums as lowercase strings
// (e.g. "rear-loaded", "half-open", "series-parallel", "dust-cap", "4x12-oversized").
// Missing fields keep their C++ defaults, so partial configs are valid input.
#include <string>
#include <nlohmann/json.hpp>
#include "boxwright/config/cabinet_config.hpp"

namespace bw {

void to_json(nlohmann::json& j, const CabinetConfig& c);
void from_json(const nlohmann::json& j, CabinetConfig& c);
void to_json(nlohmann::json& j, const SpeakerPreset& s);
void from_json(const nlohmann::json& j, SpeakerPreset& s);
void to_json(nlohmann::json& j, const MicModel& m);
void from_json(const nlohmann::json& j, MicModel& m);

// Upgrades older schema versions in place to kConfigSchemaVersion. Throws on unknown future versions.
void migrateConfigJson(nlohmann::json& j);

CabinetConfig loadConfigFile(const std::string& path);   // applies migrate + defaults + layout fill
void saveConfigFile(const CabinetConfig& c, const std::string& path);

} // namespace bw
