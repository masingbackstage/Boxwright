// test_web.cpp: the bundled web UI: request paths, media types, the bundle contents and the resource provider the page is
// served through (PARAMS.md §4).
#include <catch2/catch_test_macros.hpp>

#include <set>
#include <string>
#include <vector>

#include "WebAssets.hpp"

using namespace bw::plugin;

TEST_CASE("plugin: request paths map to bundle paths", "[plugin][web]") {
    REQUIRE(bundlePathFromRequest("/") == "index.html");
    REQUIRE(bundlePathFromRequest("") == "index.html");
    REQUIRE(bundlePathFromRequest("/bridge.js?v=2") == "bridge.js");
    REQUIRE(bundlePathFromRequest("/vendor/three/three.module.min.js#x") == "vendor/three/three.module.min.js");
}

TEST_CASE("plugin: media types let ES modules load", "[plugin][web]") {
    REQUIRE(mimeTypeFor("index.html") == "text/html");
    REQUIRE(mimeTypeFor("bridge.js") == "text/javascript");
    REQUIRE(mimeTypeFor("juce/index.js") == "text/javascript");
    REQUIRE(mimeTypeFor("style.css") == "text/css");
    REQUIRE(mimeTypeFor("data.JSON") == "application/json");
    REQUIRE(mimeTypeFor("vendor/three/LICENSE") == "text/plain");
    REQUIRE(mimeTypeFor("blob.bin") == "application/octet-stream");
}

TEST_CASE("plugin: the bundle holds the page, the bridge and JUCE's helpers, and no tests or docs", "[plugin][web]") {
    const std::vector<std::string> paths = bundledPaths();
    const std::set<std::string> have(paths.begin(), paths.end());
    for (const char* required : {"index.html", "bridge.js", "main.js", "params.js", "juce/index.js",
                                 "juce/check_native_interop.js", "vendor/three/three.module.min.js"}) {
        INFO(required);
        REQUIRE(have.count(required) == 1);
    }
    REQUIRE(have.count("package.json") == 0);
    for (const auto& path : paths) {
        INFO(path);
        REQUIRE(path.rfind("tests/", 0) != 0);
        REQUIRE(path.rfind("docs/", 0) != 0);
    }
}

TEST_CASE("plugin: every bundled file is served with its bytes and a media type", "[plugin][web]") {
    for (const auto& path : bundledPaths()) {
        INFO(path);
        const auto resource = findWebResource(path);
        REQUIRE(resource.has_value());
        REQUIRE_FALSE(resource->data.empty());
        REQUIRE_FALSE(resource->mimeType.isEmpty());
    }
}

TEST_CASE("plugin: paths outside the bundle and unknown files are not served", "[plugin][web]") {
    REQUIRE_FALSE(findWebResource("../CMakeLists.txt").has_value());
    REQUIRE_FALSE(findWebResource("vendor/../../secret").has_value());
    REQUIRE_FALSE(findWebResource("a\\b.js").has_value());
    REQUIRE_FALSE(findWebResource("missing.js").has_value());
}

TEST_CASE("plugin: the resource provider answers the page root and the bundle paths", "[plugin][web]") {
    const auto provider = makeWebResourceProvider();
    const auto root = provider(juce::String("/"));
    REQUIRE(root.has_value());
    REQUIRE(root->mimeType == juce::String("text/html"));
    const auto bridge = provider(juce::String("/bridge.js"));
    REQUIRE(bridge.has_value());
    REQUIRE(bridge->mimeType == juce::String("text/javascript"));
}
