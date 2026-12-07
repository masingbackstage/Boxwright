Boxwright @VERSION@ (Windows x64)
=================================

Physics-based guitar cabinet impulse-response generator. AGPL-3.0 (see LICENSE).

Contents
  Boxwright.vst3\   VST3 plugin
  Boxwright.exe     standalone application
  cabgen.exe        command-line IR generator (cabgen.exe --help)

Install
  VST3:       copy the Boxwright.vst3 folder to C:\Program Files\Common Files\VST3\
  Standalone: run Boxwright.exe

Runtime requirements
  Windows 10 or 11, 64-bit. The user interface uses Microsoft Edge WebView2, which ships with
  Windows 10/11 (Evergreen runtime). No Visual C++ redistributable is needed (static runtime).

Notes
  This is a pre-release for testing. Windows may show a SmartScreen warning because the
  binaries are not code-signed. IR generation runs in the background; changing the speaker,
  mounting or cutout takes a few seconds, other parameters are faster.
  Generic presets are labelled "generic / approximated".
