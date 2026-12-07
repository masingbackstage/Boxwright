#pragma once
// WebAssets.hpp: the web UI bundle (PARAMS.md §4). The files under plugin/web/ and JUCE's juce/index.js helpers are compiled
// into the binary by juce_add_binary_data. Only the paths listed in the bundle manifest that CMake generates can be
// answered, so the page cannot reach anything else in the binary or on disk.
#include <optional>
#include <string>
#include <vector>

#include <juce_gui_extra/juce_gui_extra.h>

namespace bw::plugin {

// Maps a request path ("/", "/index.html?x=1", "/juce/index.js") to a bundle path ("index.html", "juce/index.js").
// The empty path is the start page.
std::string bundlePathFromRequest(const std::string& requestPath);

// Every bundled path, in manifest order.
std::vector<std::string> bundledPaths();

// The media type for a bundled path, from its extension.
std::string mimeTypeFor(const std::string& bundlePath);

// The bytes and media type of one bundled file, or nullopt when the request is not in the bundle.
std::optional<juce::WebBrowserComponent::Resource> findWebResource(const std::string& requestPath);

// The resource provider for WebBrowserComponent::Options::withResourceProvider.
juce::WebBrowserComponent::ResourceProvider makeWebResourceProvider();

}  // namespace bw::plugin
