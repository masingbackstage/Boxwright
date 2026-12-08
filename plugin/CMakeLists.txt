# JUCE 8 plugin shell (ARCHITECTURE.md §4, §6). Configured only with BW_BUILD_PLUGIN=ON (preset `plugin`).
include(FetchContent)

# JUCE 8.0.17-security, the newest 8.0.x tag at least two weeks old when this was pinned: published 2026-11-02.
# 8.0.18-security (published 2026-12-07) is too new for the rule. Peeled commit: dabd5ad13cd869cba41046947fffc8e5ce5cd662.
FetchContent_Declare(JUCE
  GIT_REPOSITORY https://github.com/juce-framework/JUCE.git
  GIT_TAG        8.0.17-security
  GIT_SHALLOW    TRUE)
FetchContent_MakeAvailable(JUCE)

set(BW_PLUGIN_FORMATS VST3 Standalone)
if(APPLE)
  list(APPEND BW_PLUGIN_FORMATS AU)
endif()
# JUCE reads NEEDS_WEBVIEW2 on Windows only (JUCEUtils.cmake). On Windows it links WebView2 statically, which the MSVC build
# needs for the WebView2 headers.
if(WIN32)
  set(BW_NEEDS_WEBVIEW2 TRUE)
else()
  set(BW_NEEDS_WEBVIEW2 FALSE)
endif()

juce_add_plugin(Boxwright
  COMPANY_NAME "Boxwright"
  PRODUCT_NAME "Boxwright"
  BUNDLE_ID "com.boxwright.Boxwright"
  PLUGIN_MANUFACTURER_CODE Bxwr
  PLUGIN_CODE Bwrt
  FORMATS ${BW_PLUGIN_FORMATS}
  IS_SYNTH FALSE
  IS_MIDI_EFFECT FALSE
  NEEDS_MIDI_INPUT FALSE
  NEEDS_MIDI_OUTPUT FALSE
  NEEDS_WEB_BROWSER TRUE
  NEEDS_WEBVIEW2 ${BW_NEEDS_WEBVIEW2}
  COPY_PLUGIN_AFTER_BUILD FALSE
  VST3_CATEGORIES Fx
  AU_MAIN_TYPE kAudioUnitType_Effect)

# Two settings the format wrappers need (JUCE's own examples/CMake/AudioPlugin sets the same):
# - juce_audio_utils: the Standalone wrapper refuses to compile without it (juce_audio_plugin_client_Standalone.cpp:40).
#   It brings juce_audio_devices with it.
# - JUCE_VST3_CAN_REPLACE_VST2=0: the VST3 wrapper stops unless this is chosen explicitly (juce_audio_plugin_client_VST3.cpp:101).
#   The plugin never shipped a VST2 build, so the VST3 build replaces none. JUCE warns against changing this once VST3 builds
#   are released, and this is the first build, so nothing is broken by it.
target_link_libraries(Boxwright PRIVATE juce::juce_audio_utils)
target_compile_definitions(Boxwright PUBLIC JUCE_VST3_CAN_REPLACE_VST2=0)

# ---------------------------------------------------------------------------------------------------------------------
# The web UI, compiled into the plugin (PARAMS.md §4). Everything under plugin/web is served except tests/, docs/ and
# package.json, plus JUCE's two helpers, which the page loads from juce/ (bridge.js imports ./juce/index.js).
# juce_add_binary_data keeps only the basename of each file, so the basenames must be unique. The manifest maps each
# bundle path to its basename; WebAssets.cpp includes it.
# ---------------------------------------------------------------------------------------------------------------------
set(BW_WEB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/web)
file(GLOB_RECURSE BW_WEB_FILES RELATIVE ${BW_WEB_DIR} CONFIGURE_DEPENDS ${BW_WEB_DIR}/*)

set(BW_JUCE_JS_DIR ${juce_SOURCE_DIR}/modules/juce_gui_extra/native/javascript)

set(BW_BUNDLE_SOURCES "")
set(BW_BUNDLE_PATHS "")
foreach(rel IN LISTS BW_WEB_FILES)
  if(rel MATCHES "^(tests|docs)/" OR rel STREQUAL "package.json")
    continue()
  endif()
  list(APPEND BW_BUNDLE_SOURCES ${BW_WEB_DIR}/${rel})
  list(APPEND BW_BUNDLE_PATHS ${rel})
endforeach()

foreach(name IN ITEMS index.js check_native_interop.js)
  if(NOT EXISTS ${BW_JUCE_JS_DIR}/${name})
    message(FATAL_ERROR "JUCE helper ${name} not found in ${BW_JUCE_JS_DIR}: the page cannot load its bridge")
  endif()
  list(APPEND BW_BUNDLE_SOURCES ${BW_JUCE_JS_DIR}/${name})
  list(APPEND BW_BUNDLE_PATHS juce/${name})
endforeach()

set(BW_MANIFEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated)
set(BW_MANIFEST_TEXT "")
set(BW_BASENAMES "")
foreach(src path IN ZIP_LISTS BW_BUNDLE_SOURCES BW_BUNDLE_PATHS)
  get_filename_component(base ${src} NAME)
  if(base IN_LIST BW_BASENAMES)
    message(FATAL_ERROR "web bundle: two files are named ${base}; juce_add_binary_data needs unique basenames")
  endif()
  list(APPEND BW_BASENAMES ${base})
  string(APPEND BW_MANIFEST_TEXT "{\"${path}\", \"${base}\"},\n")
endforeach()
# file(CONFIGURE) only rewrites the manifest when its text changes, so the WebAssets objects are not rebuilt needlessly.
file(CONFIGURE OUTPUT ${BW_MANIFEST_DIR}/WebManifest.inc CONTENT "${BW_MANIFEST_TEXT}" @ONLY)

juce_add_binary_data(BoxwrightWebAssets
  NAMESPACE BoxwrightWeb
  HEADER_NAME BoxwrightWebData.h
  SOURCES ${BW_BUNDLE_SOURCES})

# ---------------------------------------------------------------------------------------------------------------------
# The plugin's sources, as a static library: the plugin target and the tests both link it.
# ---------------------------------------------------------------------------------------------------------------------
find_package(Threads REQUIRED)

add_library(bw_plugin_core STATIC
  src/BoxwrightEditor.cpp
  src/BoxwrightProcessor.cpp
  src/EngineGenerator.cpp
  src/EventPayloads.cpp
  src/Exporter.cpp
  src/ExtraState.cpp
  src/IrChannels.cpp
  src/IrWorker.cpp
  src/ParameterLayout.cpp
  src/ParamMapper.cpp
  src/WebAssets.cpp)
target_include_directories(bw_plugin_core PRIVATE ${BW_MANIFEST_DIR})
target_link_libraries(bw_plugin_core
  PUBLIC  juce::juce_audio_processors juce::juce_gui_extra boxwright_core bw_dsp
  PRIVATE BoxwrightWebAssets Threads::Threads bw_flags)

# On Linux JUCE sets JUCE_WEB_BROWSER and JUCE_USE_CURL per target from NEEDS_WEB_BROWSER and NEEDS_CURL
# (JUCEUtils.cmake, _juce_link_optional_libraries). The static library compiles the same headers, so it must use the same
# values, or the WebBrowserComponent class would differ between the plugin and the tests. The WebKitGTK headers come from
# the pkg-config target JUCE builds for the browser (linked, not loaded: JUCE dlopens WebKit at run time). It is PUBLIC:
# JUCE compiles its module sources into every target that links them, the test executable included, and juce_gui_extra.cpp
# needs gtk/gtk.h there too. A PRIVATE link would give the tests no include directories.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" OR CMAKE_SYSTEM_NAME MATCHES ".*BSD")
  # The plugin hosts no LADSPA plugins. With the host on, JUCE includes ladspa.h, which comes from ladspa-sdk, so it is off.
  target_compile_definitions(bw_plugin_core PUBLIC JUCE_WEB_BROWSER=1 JUCE_USE_CURL=0 JUCE_PLUGINHOST_LADSPA=0)
  target_link_libraries(bw_plugin_core PUBLIC juce::pkgconfig_JUCE_BROWSER_LINUX_DEPS)
  # The web view runs its helper in a separate process (JUCE_USE_EXTERNAL_TEMPORARY_SUBPROCESS). JUCE adds that define and the
  # embedded helper to the plugin target only (_juce_link_optional_libraries); the library needs the same define.
  juce_link_with_embedded_linux_subprocess(bw_plugin_core)
endif()

# Windows: JUCE links WebView2 to the plugin target only (NEEDS_WEBVIEW2 above). The library compiles the web browser component
# too, so it needs the WebView2 headers, and the static-loader define, which JUCE's CMake does not set (juce_gui_extra.h defaults
# it to 0, the dynamically loaded loader).
if(WIN32)
  target_compile_definitions(Boxwright PUBLIC JUCE_USE_WIN_WEBVIEW2_WITH_STATIC_LINKING=1)
  target_compile_definitions(bw_plugin_core PUBLIC JUCE_USE_WIN_WEBVIEW2_WITH_STATIC_LINKING=1)
  target_link_libraries(bw_plugin_core PUBLIC juce::juce_webview2)
endif()

# Apple needs nothing more here: juce::juce_gui_extra lists WebKit as a framework (juce_gui_extra.h), and JUCEModuleSupport.cmake
# links a module's frameworks on the module's INTERFACE, so the PUBLIC link above brings WebKit to the library and the tests.

# ---------------------------------------------------------------------------------------------------------------------
# The plugin binary: the entry point, linked to the static library.
# ---------------------------------------------------------------------------------------------------------------------
target_sources(Boxwright PRIVATE src/PluginEntry.cpp)
target_link_libraries(Boxwright PRIVATE bw_plugin_core bw_flags)

# ---------------------------------------------------------------------------------------------------------------------
# Tests (plugin/tests): Catch2 v3, tagged [plugin]. Built with BW_BUILD_TESTS, like the core and dsp tests.
# ---------------------------------------------------------------------------------------------------------------------
if(BW_BUILD_TESTS)
  include(Catch)
  add_executable(bw_plugin_tests
    tests/rt_alloc_hooks.cpp
    tests/test_support.cpp
    tests/test_parameters.cpp
    tests/test_worker.cpp
    tests/test_channels.cpp
    tests/test_processor.cpp
    tests/test_state.cpp
    tests/test_payloads.cpp
    tests/test_presets.cpp
    tests/test_web.cpp)
  target_include_directories(bw_plugin_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_compile_definitions(bw_plugin_tests PRIVATE BW_PLUGIN_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
  target_link_libraries(bw_plugin_tests PRIVATE bw_plugin_core bw_flags Catch2::Catch2WithMain Threads::Threads)
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" OR CMAKE_SYSTEM_NAME MATCHES ".*BSD")
    # The tests compile JUCE's web view too, so they take the same helper define as the library (see above).
    juce_link_with_embedded_linux_subprocess(bw_plugin_tests)
  endif()
  catch_discover_tests(bw_plugin_tests DISCOVERY_MODE PRE_TEST)
endif()
