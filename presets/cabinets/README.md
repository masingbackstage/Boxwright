# Cabinet presets

Eight built-in cabinets, defined in `core/src/config/presets.cpp` (`builtinCabinets()`). Each JSON file in this folder is a
full `CabinetConfig` that `bw::loadConfigFile` loads and validates, with a `preset` object beside it (`id`, `name`,
`provenance`, `note`, `generic`).

Everything here is **generic / approximated**. The sizes are approximations taken from listings of named products, the
speakers are the three generic built-ins, and no value is a measurement of a named product.

The files are generated from the built-in values by the hidden test `bw_core_tests "[writepresets]"`. After you change a
built-in, regenerate the files and commit them. `core/tests/config/test_cabinet_presets.cpp` checks that the files and the
built-ins agree.

## The presets

Sizes are external, width × height × depth, in mm. Every preset uses the layout's default driver positions, a front-loaded
mounting with cutout radius 0.141 m (the `MountingConfig` default), 18 mm walls and baffle, birch ply, and the default
amp output resistance and wiring (auto).

| id | name | W × H × D (mm) | layout | back | speaker | size source |
|---|---|---|---|---|---|---|
| `generic-1x12-open-combo` | 1x12 open-back combo, generic / approximated | 460 × 410 × 250 | 1x12 | open (assumed) | ceramic | Fender Blues Junior 1x12 combo |
| `generic-1x12-closed` | 1x12 closed cabinet, generic / approximated | 500 × 470 × 290 | 1x12 | closed (assumed) | ceramic | Marshall 1912 with Celestion G12B-150 |
| `generic-2x12-open-combo` | 2x12 open-back combo, generic / approximated | 710 × 560 × 270 | 2x12 | open | ceramic | Vox V212C |
| `generic-2x12-closed` | 2x12 closed cabinet, generic / approximated | 740 × 600 × 305 | 2x12 | closed | high-power | Marshall 1936 |
| `generic-2x12-half-open-combo` | 2x12 half-open combo, generic / approximated | 704 × 566 × 262 | 2x12 | half-open (assumed) | alnico | Vox AC30 combo |
| `generic-4x12-closed` | 4x12 straight closed cabinet, generic / approximated | 770 × 755 × 365 | 4x12 | closed | high-power | Marshall 1960A (angled model) |
| `generic-4x12-oversized-closed` | 4x12 oversized closed cabinet, generic / approximated | 800 × 820 × 380 | 4x12-oversized | closed | high-power | none: the layout default size |
| `generic-4x12-slant-closed` | 4x12 slanted closed cabinet, generic / approximated | 770 × 755 × 365 | 4x12-slant | closed (assumed) | high-power | Marshall 1960A (angled), size; the 15° slant is generic |

Per-preset values that differ from the common settings:

- **Grille cloth** is on for the three combos (`generic-1x12-open-combo`, `generic-2x12-open-combo`,
  `generic-2x12-half-open-combo`), at the default flow resistance of 50 Pa·s/m. MODEL §8.6 gives 20 to 100 Pa·s/m as the
  typical range. It is off for the cabinets.
- **Half-open opening** (`generic-2x12-half-open-combo`): the top opening spans the full internal width and 30 % of the
  internal height, flush with the top of the back (MODEL §5.5). The plugin builds the same geometry from its
  "opening height" control.
- **Backs of open cabinets** have no back panel; the back thickness is unused (MODEL §5.1).
- **Slant** (`generic-4x12-slant-closed`): the upper half of the front baffle leans back 15° from mid-height (MODEL §5.6.1),
  and the two upper drivers sit on that tilted plane. The angle is generic, not measured: see the sources below.

## What is approximated or assumed

- **Sizes** are the external size from the listing, converted to mm and rounded to 10 mm, except the AC30 combo and the
  1960A, which are given to 1 mm. Where a listing gives its figures in another axis order, they were reordered to
  width × height × depth.
- **Back types** are assumed where the listing does not state the construction: the two open combos' backs are typical
  of their type, the 1x12 closed and the half-open combo are assumed, and the 2x12 closed back comes from a customer
  review rather than the spec sheet.
- **Mounting** is front-loaded for every preset. This is an assumption; I did not find a source that settles the
  mounting of these cabinets.
- **Speakers** are the generic built-ins, chosen by type. The alnico choice for the half-open combo follows a listing
  that says the AC30C2X is sold with blue alnico speakers. The preset is still a generic alnico speaker, not that
  product's speaker.
- **Panel material** is birch ply throughout. The material reaches the IR only when panels are enabled (MODEL §9.1), and
  `enablePanels` is off by default, so the material has no effect on these presets' IRs as shipped.
- **4x12 straight closed** takes the size of the angled 1960A. The straight form is assumed to share it.
- **4x12 oversized closed** has no listing source. Its size is the layout default from `layouts.cpp`
  (0.80 × 0.82 × 0.38 m), so it is an unsourced placeholder. A standard-size Mesa Rectifier 4x12 listing (76.5 × 83.5 ×
  36.2 cm) was found, but it is not an oversized cabinet, so it was not used.
- **4x12 slanted closed** takes the size of the 1960A angled listing, as the straight preset does, and the back is assumed
  closed. Its **15° slant is generic** ("generic / approximated"). No official Marshall drawing or measured baffle angle
  was found. The sources below give different figures: one guitar-gear article gives about 15°, and one DIY replica build
  guide gives 11° for the upper pair. Those figures come from search-result summaries, and I did not check the full
  pages. 15° is within the admissible range (MODEL §5.6.7(iv)). A measured angle should replace it when one is found.

## Sources

Dimensions were taken from these pages. Retailer figures are not always identical; where they differ, the figure
used is the one in the table.

- Fender Blues Junior 1x12 combo: <https://reverb.com/item/100772075-fender-blues-junior-iv-30th-anniversary> lists
  40.8 cm high, 45.72 cm wide and 23.31 cm deep. Most other listings give a depth of about 24.9 cm, so 250 mm was used.
- Marshall 1912 (Celestion G12B-150): GAK <https://www.gak.co.uk/en/marshall-1912/4376> and Musicstreet
  <https://www.musicstreet.co.uk/de/products/used-marshall-1912-1x12-speaker-cab> list 500 × 470 × 290 mm.
- Vox V212C 2x12: Guitar Center <https://www.guitarcenter.com/Vox/V212C-Custom-2X12-Speaker-Cabinet.gc> gives about 71 × 56 × 27 cm.
  Its open back is as the cabinet is sold; I did not confirm it against a second source.
- Marshall 1936 2x12: <https://www.marshall.com/us/en/product/1936-2x12-cabinet> lists 740 × 600 × 305 mm.
- Vox AC30 combo: BH Photo <https://www.bhphotovideo.com/c/product/1182946-REG/vox_custom_ac30c2x_guitar_amplifier.html>
  gives 70.4 × 56.6 × 26.2 cm. The blue alnico speakers are noted in
  <https://reverb.com/item/10548791-vox-ac30c2x-2x12-combo-guitar-amplifier-with-celestion-blue-alnico-speakers>.
- Marshall 1960A 4x12 (angled): <https://www.marshall.com/us/en/product/1960a-4x12-angled-cabinet?pid=1007269> gives
  about 77 × 75.5 × 36.5 cm.
- Slant angle (unverified, from search-result summaries): a guitar-gear article on the 1960A,
  <https://guitargangsters.net/0a0ddcbc369a-guitargangsters-rank451-marshall-1960a-4x12-cabinet/>, puts the upper baffle's
  tilt at about 15°. A DIY replica build guide, <https://www.edwinj.com/how-to-build-a-1960a-marshall-4x12-replica-guitar-speaker-cabinet/>,
  gives 11° for the upper pair of speakers.

## Known limit: half-open validation

`bw::validate` (`core/src/config/layouts.cpp`) checks that the half-open opening lies inside the back panel by comparing
exact doubles: it requires `x0 ≥ wallThickness` and `y1 ≤ height − wallThickness`. An opening that spans the full
internal width, or that sits flush with the top, lies exactly on those bounds. Floating-point rounding can move it a
fraction of a micrometre outside, and then validation fails for a size that is correct on paper. The shipped half-open
preset passes. Some sizes do not, and the plugin's half-open mode inherits the problem. A tolerance on those two
comparisons would remove it. That change is in `layouts.cpp`, outside this preset module.
