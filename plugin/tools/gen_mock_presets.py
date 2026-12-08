#!/usr/bin/env python3
# Writes plugin/web/mock-presets.js: the nine programs the mock backend offers (PARAMS.md §4). Program 0 is the default
# configuration (presets::defaultConfig()), and programs 1 to 8 are the cabinet presets from presets/cabinets/*.json in
# builtinCabinets() order (core/src/config/presets.cpp). Each program holds the cabinet group in UI units (PARAMS.md §1): the
# 20 parameters from layout to ampOutputResistance, then slantAngle, enablePanels, panelMaterial, tolex and panelBoundary.
# Usage, from the repository root:
#   python3 -I plugin/tools/gen_mock_presets.py . plugin/web/mock-presets.js
# plugin/web/tests/preset-contract.test.mjs converts the JSON again and checks every value, so run this after any change
# to a cabinet JSON file, then run npm test in plugin/web.
import json
import sys
from pathlib import Path

ORDER = [  # core/src/config/presets.cpp, builtinCabinets(); the slanted cabinet is last
    "generic-1x12-open-combo",
    "generic-1x12-closed",
    "generic-2x12-open-combo",
    "generic-2x12-closed",
    "generic-2x12-half-open-combo",
    "generic-4x12-closed",
    "generic-4x12-oversized-closed",
    "generic-4x12-slant-closed",
]
LAYOUT = {"1x12": 0, "2x12": 1, "4x12": 2, "4x12-oversized": 3, "4x12-slant": 5}  # PARAMS.md §1 (4 is Custom)
BACK = {"closed": 0, "open": 1, "half-open": 2}
MOUNT = {"front-loaded": 0, "rear-loaded": 1}
EDGE = {"square": 0, "chamfer": 1, "roundover": 2}
SPEAKER = {"generic-12-ceramic": 0, "generic-12-alnico": 1, "generic-12-highpower": 2}
WIRING = {"auto": 0, "parallel": 1, "series": 2, "series-parallel": 3}
PANEL_MATERIAL = {"birch_ply": 0, "poplar_ply": 1, "mdf": 2, "pine": 3}  # core/src/config/materials.cpp, panelMaterials()
PANEL_BOUNDARY = {"simply-supported": 0, "clamped": 1}  # core/src/config/json.cpp, kPanelBoundaryNames

# Program 0 is presets::defaultConfig() (plugin/src/BoxwrightProcessor.cpp), not a file under presets/cabinets. Its cabinet
# group is the CabinetConfig header defaults (core/include/boxwright/config/cabinet_config.hpp) on the 1x12 layout, in UI
# units, and applyLayout places the one driver at the baffle centre. plugin/web/tests/preset-contract.test.mjs checks these
# values against the defaults in plugin/web/params.js, so a change to either side fails there.
DEFAULT_PROGRAM = {
    "id": "default",
    "name": "Default (1x12 closed, generic / approximated)",  # PARAMS.md §4, BoxwrightProcessor.cpp
    "provenance": "bw::presets::defaultConfig()",
    "note": "",  # CabinetPreset::note is left empty for program 0
    "generic": True,
    "values": [
        ("layout", 0),  # Layout::L1x12
        ("width", 51),  # Cabinet::width 0.51 m
        ("height", 46),  # Cabinet::height 0.46 m
        ("depth", 27),  # Cabinet::depth 0.27 m
        ("wallThickness", 18),  # 0.018 m
        ("baffleThickness", 18),  # 0.018 m
        ("backThickness", 12),  # 0.012 m
        ("backType", 0),  # BackType::Closed
        ("openingHeight", 20),  # unused by a closed back; the default of params.js
        ("liningThickness", 0),  # 0 m
        ("liningCoverage", 100),  # liningCoverage 1.0
        ("fillFraction", 0),  # fillFraction 0
        ("grilleCloth", "false"),  # grilleCloth false
        ("mounting", 1),  # Mounting::RearLoaded
        ("cutoutDiameter", 28.2),  # cutoutRadius 0.141 m
        ("edgeProfile", 0),  # EdgeProfile::Square
        ("edgeSize", 3),  # edgeSize 0.003 m
        ("speaker", 0),  # generic-12-ceramic, the first built-in speaker
        ("wiring", 0),  # WiringKind::Auto
        ("ampOutputResistance", 0.1),  # outputResistance 0.1 Ω
        ("slantAngle", 0),  # slantAngleDeg 0
        ("enablePanels", "false"),  # ModelOptions::enablePanels false
        ("panelMaterial", 0),  # materialId birch_ply
        ("tolex", "true"),  # tolex true
        ("panelBoundary", 0),  # PanelBoundary::SimplySupported
    ],
}


def num(x):
    x = round(float(x), 6)
    return str(int(x)) if x == int(x) else repr(x)


def js_str(s):
    return json.dumps(s, ensure_ascii=False)


def cabinet_values(d):
    c, m, s, w, a, model = d["cabinet"], d["mounting"], d["speaker"], d["wiring"], d["amp"], d["model"]
    back = BACK[c["backType"]]
    if back == 2:  # the inverse of mapToConfig: a percentage of the internal back height (ParamMapper.cpp)
        opening = 100.0 * c["openingHeight"] / (c["height"] - 2.0 * c["wallThickness"])
    else:
        opening = 20.0  # not used by a closed or open back; the default of ParamValues / params.js
    return [
        ("layout", LAYOUT[c["layout"]]),
        ("width", 100.0 * c["width"]),
        ("height", 100.0 * c["height"]),
        ("depth", 100.0 * c["depth"]),
        ("wallThickness", 1000.0 * c["wallThickness"]),
        ("baffleThickness", 1000.0 * c["baffleThickness"]),
        ("backThickness", 1000.0 * c["backThickness"]),
        ("backType", back),
        ("openingHeight", opening),
        ("liningThickness", 1000.0 * c["liningThickness"]),
        ("liningCoverage", 100.0 * c["liningCoverage"]),
        ("fillFraction", 100.0 * c["fillFraction"]),
        ("grilleCloth", "true" if c["grilleCloth"] else "false"),
        ("mounting", MOUNT[m["mounting"]]),
        ("cutoutDiameter", 200.0 * m["cutoutRadius"]),
        ("edgeProfile", EDGE[m["edgeProfile"]]),
        ("edgeSize", 1000.0 * m["edgeSize"]),
        ("speaker", SPEAKER[s["id"]]),
        ("wiring", WIRING[w["kind"]]),
        ("ampOutputResistance", a["outputResistance"]),
        ("slantAngle", c["slantAngleDeg"]),  # degrees; 0 except on the slanted layout
        ("enablePanels", "true" if model["enablePanels"] else "false"),
        ("panelMaterial", PANEL_MATERIAL[c["materialId"]]),
        ("tolex", "true" if c["tolex"] else "false"),
        ("panelBoundary", PANEL_BOUNDARY[c["panelBoundary"]]),
    ]


def cabinet_program(pid, repo):
    d = json.loads((repo / "presets" / "cabinets" / f"{pid}.json").read_text(encoding="utf-8"))
    p = d["preset"]
    assert p["id"] == pid, (pid, p["id"])
    assert p["generic"] is True, pid
    return {
        "id": pid,
        "name": p["name"],
        "provenance": p["provenance"],
        "note": p["note"],
        "generic": True,
        "values": cabinet_values(d),
    }


def render(program):
    lines = [f"        {key}: {v if isinstance(v, str) else num(v)}," for key, v in program["values"]]
    return "\n".join(
        [
            "  {",
            f"    id: {js_str(program['id'])},",
            f"    name: {js_str(program['name'])},",
            f"    provenance: {js_str(program['provenance'])},",
            f"    note: {js_str(program['note'])},",
            f"    generic: {'true' if program['generic'] else 'false'},",
            "    values: {",
            *lines,
            "    },",
            "  },",
        ]
    )


def main():
    repo = Path(sys.argv[1])
    out = Path(sys.argv[2])
    programs = [DEFAULT_PROGRAM] + [cabinet_program(pid, repo) for pid in ORDER]
    body = "\n".join(render(program) for program in programs)
    text = f"""// mock-presets.js: the programs the mock backend offers (PARAMS.md §4: loadPreset and presets).
//
// Generated by plugin/tools/gen_mock_presets.py. Do not edit by hand. Program 0 is the default configuration
// (presets::defaultConfig()); programs 1 to 8 are the cabinet presets from presets/cabinets/*.json, in builtinCabinets()
// order (core/src/config/presets.cpp). The `values` are the cabinet group in UI units (PARAMS.md §1): cm, mm, %, degrees
// and choice indices. plugin/web/tests/preset-contract.test.mjs converts the JSON again and checks every value, so a change
// to one side only fails there.
// Generic / approximated: sizes and back types come from listings, not measurements (presets/cabinets/README.md).

export const MOCK_PRESETS = [
{body}
];
"""
    out.write_text(text, encoding="utf-8")
    print(f"wrote {out} ({len(programs)} programs)")


if __name__ == "__main__":
    main()
