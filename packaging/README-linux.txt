Boxwright @VERSION@ (Linux x86_64)
==================================

Physics-based guitar cabinet impulse-response generator. AGPL-3.0 (see LICENSE).

Contents
  Boxwright.vst3/   VST3 plugin
  Boxwright         standalone application
  cabgen            command-line IR generator (cabgen --help)

Install
  VST3:       copy Boxwright.vst3 to ~/.vst3/  (or /usr/lib/vst3/ for all users)
  Standalone: run ./Boxwright

Runtime requirements
  glibc 2.35 or newer (Ubuntu 22.04, Debian 12, Fedora 36, Arch, ... or newer)
  WebKitGTK 4.1 and GTK 3 for the user interface:
    Debian/Ubuntu: sudo apt install libwebkit2gtk-4.1-0
    Fedora:        sudo dnf install webkit2gtk4.1
    Arch:          sudo pacman -S webkit2gtk-4.1
  ALSA (or JACK) for the standalone application.

Notes
  This is a pre-release for testing. IR generation runs in the background; changing the
  speaker, mounting or cutout takes a few seconds, other parameters are faster.
  Generic presets are labelled "generic / approximated".
