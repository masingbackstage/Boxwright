// Parameter table for the Boxwright UI: one entry per automatable parameter in plugin/PARAMS.md §1.
//
// This table only describes how controls look and what the mock backend starts from. The host
// (APVTS) is authoritative for ranges, choices and values: the UI uses the `properties` it receives
// through the bridge. tests/params-contract.test.mjs checks this table against PARAMS.md, so IDs, types,
// ranges and choice lists must stay in step with that file. IDs are stable forever.
//
// Units are the UI units from PARAMS.md (cm, mm, %, deg, Ω, dB). The `def` values are the
// defaults of bw::presets::defaultConfig() converted to UI units, except where PARAMS.md gives no
// default (opening height, which the mock starts at 20 %).

// The panels, in the order they are shown. Each parameter belongs to one group (below).
export const GROUPS = [
  { id: "cabinet", title: "Cabinet" },
  { id: "back", title: "Back / lining" },
  { id: "panels", title: "Panels" },
  { id: "mounting", title: "Mounting" },
  { id: "speaker", title: "Speaker" },
  { id: "mic", title: "Mic" },
  { id: "output", title: "Output" },
];

// Fields:
//   type      "float" | "choice" | "bool"
//   group     one of GROUPS[].id
//   label     text shown in the panel
//   unit      display unit (floats); `unitGap` = "" for "°"-style suffixes
//   decimals  digits shown for floats
//   min,max   range from PARAMS.md §1 (floats)
//   skew      JUCE NormalisableRange skew used by the mock (1 = linear)
//   choices   enumerated choices from PARAMS.md (choice params); `mockChoices` where the host supplies them
//   def       default in UI units (float), index (choice), boolean (bool)
//   help      tooltip text
//
// `mockChoices` are the host's own names (presets::builtinSpeakers / builtinMics, with the speaker "Custom" at index 3 and the
// V30-style speaker appended after it, PARAMS.md §1), in the host's order.
// Appending a mic keeps saved state, but it changes what a stored normalised value selects (PARAMS.md §1).
export const PARAMS = [
  // ---- Cabinet ------------------------------------------------------------------------------
  { id: "layout", type: "choice", group: "cabinet", label: "Layout",
    choices: ["1x12", "2x12", "4x12", "4x12 oversized", "Custom", "4x12 slanted"], def: 0,
    help: "Driver layout. Changing it does not resize the cabinet; use \"Use typical size\"." },
  { id: "width", type: "float", group: "cabinet", label: "Width", unit: "cm", decimals: 1, min: 25, max: 120, def: 51,
    help: "External width." },
  { id: "height", type: "float", group: "cabinet", label: "Height", unit: "cm", decimals: 1, min: 25, max: 100, def: 46,
    help: "External height." },
  { id: "depth", type: "float", group: "cabinet", label: "Depth", unit: "cm", decimals: 1, min: 15, max: 60, def: 27,
    help: "External depth, baffle front to back panel." },
  { id: "wallThickness", type: "float", group: "cabinet", label: "Wall thickness", unit: "mm", decimals: 1, min: 9, max: 30, def: 18 },
  { id: "baffleThickness", type: "float", group: "cabinet", label: "Baffle thickness", unit: "mm", decimals: 1, min: 9, max: 30, def: 18,
    help: "Also the length of the cutout duct for rear-loaded speakers." },
  { id: "backThickness", type: "float", group: "cabinet", label: "Back thickness", unit: "mm", decimals: 1, min: 6, max: 25, def: 12 },

  // ---- Back / lining ------------------------------------------------------------------------
  { id: "backType", type: "choice", group: "back", label: "Back", choices: ["Closed", "Open", "Half-open"], def: 0 },
  { id: "openingHeight", type: "float", group: "back", label: "Opening height", unit: "%", decimals: 0, min: 2, max: 100, def: 20,
    help: "Percent of the internal back height. The opening spans the full internal width and hangs from the top of the back." },
  { id: "liningThickness", type: "float", group: "back", label: "Lining thickness", unit: "mm", decimals: 1, min: 0, max: 50, def: 0 },
  { id: "liningCoverage", type: "float", group: "back", label: "Lining coverage", unit: "%", decimals: 0, min: 0, max: 100, def: 100 },
  { id: "fillFraction", type: "float", group: "back", label: "Fill", unit: "%", decimals: 0, min: 0, max: 100, def: 0,
    help: "Fraction of the net volume filled with absorbent material." },
  { id: "grilleCloth", type: "bool", group: "back", label: "Grille cloth", def: false },

  // ---- Mounting -----------------------------------------------------------------------------
  { id: "mounting", type: "choice", group: "mounting", label: "Mounting", choices: ["Front-loaded", "Rear-loaded"], def: 1 },
  { id: "cutoutDiameter", type: "float", group: "mounting", label: "Cutout diameter", unit: "cm", decimals: 1, min: 24, max: 32, def: 28.2 },
  { id: "edgeProfile", type: "choice", group: "mounting", label: "Edge profile", choices: ["Square", "Chamfer", "Roundover"], def: 0 },
  { id: "edgeSize", type: "float", group: "mounting", label: "Edge size", unit: "mm", decimals: 1, min: 0, max: 15, def: 3 },

  // ---- Speaker ------------------------------------------------------------------------------
  { id: "speaker", type: "choice", group: "speaker", label: "Speaker", def: 0,
    mockChoices: [
      "Generic 12\" ceramic guitar speaker",
      "Generic 12\" alnico guitar speaker",
      "Generic 12\" high-power guitar speaker",
      "Custom",
      "V30-style 12\" ceramic (fitted to Celestion published response)",
    ],
    help: "Speaker preset. Built-in presets are generic / approximated unless a cited source is attached." },
  { id: "wiring", type: "choice", group: "speaker", label: "Wiring", choices: ["Auto", "Parallel", "Series", "Series-parallel"], def: 0 },
  { id: "ampOutputResistance", type: "float", group: "speaker", label: "Amp output resistance", unit: "Ω", decimals: 2,
    min: 0, max: 50, skew: 0.2, def: 0.1,
    help: "Amplifier output resistance (source impedance of the drive). Low values have the most travel." },

  // ---- Mic ----------------------------------------------------------------------------------
  { id: "mic", type: "choice", group: "mic", label: "Microphone", def: 0,
    mockChoices: [
      "Dynamic cardioid (57-style), generic",
      "Ribbon figure-8, generic",
      "Small-diaphragm condenser, generic",
      "Large-diaphragm condenser, generic",
      "421-style dynamic cardioid, generic",
    ],
    help: "Microphone model. Built-in models are generic / approximated." },
  { id: "micSpeaker", type: "choice", group: "mic", label: "Driver", choices: ["1", "2", "3", "4"], def: 0,
    help: "Driver the offsets refer to (clamped to the number of drivers)." },
  { id: "micOffsetX", type: "float", group: "mic", label: "Offset X", unit: "cm", decimals: 1, min: -20, max: 20, def: 0,
    help: "Horizontal offset from the selected cone centre, in the baffle plane." },
  { id: "micOffsetY", type: "float", group: "mic", label: "Offset Y", unit: "cm", decimals: 1, min: -20, max: 20, def: 0,
    help: "Vertical offset from the selected cone centre, in the baffle plane." },
  { id: "micDistance", type: "float", group: "mic", label: "Distance", unit: "cm", decimals: 1, min: 0, max: 100, def: 2,
    help: "Distance from the reference plane along the baffle normal." },
  { id: "micReference", type: "choice", group: "mic", label: "Reference", choices: ["Dust cap", "Cone rim", "Baffle plane"], def: 0,
    help: "Plane the distance is measured from." },
  { id: "micTilt", type: "float", group: "mic", label: "Tilt", unit: "°", unitGap: "", decimals: 1, min: 0, max: 90, def: 0,
    help: "Angle between the mic axis and the baffle normal." },
  { id: "micTiltAzimuth", type: "float", group: "mic", label: "Tilt azimuth", unit: "°", unitGap: "", decimals: 0, min: -180, max: 180, def: 0,
    help: "0° tilts toward the cone centre (when the offset is non-zero)." },

  // ---- Output -------------------------------------------------------------------------------
  { id: "irLength", type: "choice", group: "output", label: "IR length", choices: ["1024", "2048", "4096", "8192"], def: 1,
    help: "IR length in samples." },
  { id: "normalization", type: "choice", group: "output", label: "Normalization", choices: ["None (physical)", "Peak", "Loudness"], def: 0 },
  { id: "trimDelay", type: "bool", group: "output", label: "Trim bulk delay", def: true },
  { id: "outputGain", type: "float", group: "output", label: "Output gain", unit: "dB", decimals: 1, signed: true, min: -24, max: 24, def: 0,
    help: "Post-convolution gain in the processor. Not part of the IR." },
  { id: "mix", type: "float", group: "output", label: "Mix", unit: "%", decimals: 0, min: 0, max: 100, def: 100,
    help: "Dry/wet mix in the processor." },
  { id: "bypass", type: "bool", group: "output", label: "Bypass", def: false },

  // ---- Appended in version 3 (PARAMS.md §1): slant angle, then the panel settings. The slant angle is
  // shown in the Cabinet section, after backThickness, because the sections list the entries in array order.
  { id: "slantAngle", type: "float", group: "cabinet", label: "Slant angle", unit: "°", unitGap: "", decimals: 1, min: 0, max: 89.9, def: 0,
    help: "Slanted 4x12 only: the upper half of the front baffle leans back by this angle from mid-height. Other layouts ignore it." },
  { id: "enablePanels", type: "bool", group: "panels", label: "Panel vibration", def: false,
    help: "Models the cabinet panels as vibrating plates. Makes regeneration much slower: about 10 s more on a 1x12 and about 90 s on a 4x12 (48 kHz)." },
  { id: "panelMaterial", type: "choice", group: "panels", label: "Panel material", def: 0,
    mockChoices: ["Birch plywood", "Poplar plywood", "Medium-density fibreboard (MDF)", "Pine, solid softwood"],
    help: "Material of the cabinet panels. Used only when panel vibration is on." },
  { id: "tolex", type: "bool", group: "panels", label: "Tolex covering", def: true,
    help: "Tolex covering on the panels. Used only when panel vibration is on." },
  { id: "panelBoundary", type: "choice", group: "panels", label: "Panel boundary", choices: ["Simply supported", "Clamped"], def: 0,
    help: "Edge condition of the panels. Used only when panel vibration is on." },
];

export const PARAM_BY_ID = new Map(PARAMS.map((p) => [p.id, p]));

// Sample rates and lengths offered by the export panel (PARAMS.md §4 exportIr). "host" = the
// sample rate of the current IR as reported by the host.
export const EXPORT_RATES = [44100, 48000, 88200, 96000];
export const EXPORT_LENGTHS = [1024, 2048, 4096, 8192];
export const EXPORT_FORMATS = [
  { id: "wav24", label: "WAV 24-bit" },
  { id: "wav32f", label: "WAV 32-bit float" },
];

// Typical external sizes (metres → cm) used only by the mock for useTypicalSize.
export const MOCK_TYPICAL_SIZE_CM = {
  "1x12": [51, 46, 27],
  "2x12": [71, 56, 27],
  "4x12": [74, 90, 27],
  "4x12 oversized": [80, 100, 30],
  "4x12 slanted": [76, 76, 36],
  Custom: [51, 46, 27],
};
