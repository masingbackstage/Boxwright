// BoxwrightEditor.cpp: see BoxwrightEditor.hpp.
#include "BoxwrightEditor.hpp"

#include <cmath>
#include <cstddef>
#include <optional>
#include <string>

#include "ParameterIds.hpp"
#include "WebAssets.hpp"

namespace bw::plugin {
namespace {

// The web UI is laid out for these sizes: 1100 x 720 by default and 900 x 600 at the minimum (plugin/web/README.md).
constexpr int kDefaultWidth = 1100;
constexpr int kDefaultHeight = 720;
constexpr int kMinWidth = 900;
constexpr int kMinHeight = 600;
constexpr int kMaxWidth = 2400;
constexpr int kMaxHeight = 1600;

// Events leave on this period. The processor reports each kind at most once per call, so each kind goes out at most
// 1000 / 34 = 29 times a second, inside the 30 a second of PARAMS.md §4.
constexpr int kEventTimerMs = 34;

// The largest IR length a request may name. Anything larger is refused before it is compared with the four choices.
constexpr double kMaxRequestedLength = 1048576.0;

// The largest preset index a request may name. A larger one is refused before it is converted to an int.
constexpr double kMaxRequestedPreset = 1024.0;

// The reply to exportIr: { ok, path, error } (PARAMS.md §4).
juce::var exportReply(bool ok, const std::string& path, const std::string& error) {
    juce::DynamicObject::Ptr object = new juce::DynamicObject();
    object->setProperty("ok", ok);
    object->setProperty("path", juce::String(path));
    object->setProperty("error", juce::String(error));
    return juce::var(object.get());
}

// A numeric field of a request object, or nullopt when it is missing or not a number.
std::optional<double> numberField(const juce::var& object, const char* name) {
    const juce::var value = object.getProperty(juce::Identifier(name), juce::var());
    if (!value.isDouble() && !value.isInt() && !value.isInt64()) return std::nullopt;
    return static_cast<double>(value);
}

// The export request from the page: { sampleRate, length, format }. A field that is missing or malformed becomes a value
// that validateExportOptions refuses, so a request the page did not fully specify writes nothing.
ExportOptions parseExportOptions(const juce::var& request) {
    ExportOptions options;
    options.sampleRate = numberField(request, "sampleRate").value_or(0.0);
    const double length = numberField(request, "length").value_or(0.0);
    const bool wholeLength =
        std::isfinite(length) && length == std::floor(length) && length >= 1.0 && length <= kMaxRequestedLength;
    options.length = wholeLength ? static_cast<int>(length) : 0;
    options.format = request.getProperty(juce::Identifier("format"), juce::var()).toString().toStdString();
    return options;
}

// The slot a snapshot request names, "A" or "B" (PARAMS.md §4), or nothing when it names neither.
std::optional<SnapshotSlot> snapshotSlotField(const juce::Array<juce::var>& args) {
    const juce::var request = args.isEmpty() ? juce::var() : args[0];
    return snapshotSlotFromName(request.getProperty(juce::Identifier("slot"), juce::var()).toString().toStdString());
}

// The reply to a snapshot call: { ok, slot, error } (PARAMS.md §4).
juce::var snapshotReply(const SnapshotReply& reply) {
    juce::DynamicObject::Ptr object = new juce::DynamicObject();
    object->setProperty("ok", reply.ok);
    object->setProperty("slot", juce::String(snapshotSlotName(reply.slot)));
    object->setProperty("error", juce::String(reply.error));
    return juce::var(object.get());
}

// The reply when a request names no slot. Nothing was done, so no slot is reported.
juce::var unknownSnapshotSlotReply() {
    juce::DynamicObject::Ptr object = new juce::DynamicObject();
    object->setProperty("ok", false);
    object->setProperty("slot", juce::String());
    object->setProperty("error", juce::String("Unknown snapshot slot."));
    return juce::var(object.get());
}

// The preset index a request names: a whole number from 0 up, or nullopt when it names none. The processor refuses an index it
// does not hold (PARAMS.md §4).
std::optional<int> presetIndexField(const juce::Array<juce::var>& args) {
    const juce::var request = args.isEmpty() ? juce::var() : args[0];
    const auto index = numberField(request, "index");
    if (!index || !std::isfinite(*index) || *index != std::floor(*index)) return std::nullopt;
    if (*index < 0.0 || *index > kMaxRequestedPreset) return std::nullopt;
    return static_cast<int>(*index);
}

// The reply to loadPreset: { ok, index, error } (PARAMS.md §4).
juce::var presetReply(const PresetReply& reply) {
    juce::DynamicObject::Ptr object = new juce::DynamicObject();
    object->setProperty("ok", reply.ok);
    object->setProperty("index", reply.index);
    object->setProperty("error", juce::String(reply.error));
    return juce::var(object.get());
}

}  // namespace

BoxwrightEditor::BoxwrightEditor(BoxwrightProcessor& processor)
    : juce::AudioProcessorEditor(processor), processor_(processor) {
    setResizable(true, true);
    setResizeLimits(kMinWidth, kMinHeight, kMaxWidth, kMaxHeight);
    setSize(kDefaultWidth, kDefaultHeight);
    bindControls();
    createWebView();
    startTimer(kEventTimerMs);
}

BoxwrightEditor::~BoxwrightEditor() {
    stopTimer();
    // The native functions capture this editor, so the web view goes first, and then the dialog that may still call back.
    web_.reset();
    chooser_.reset();
}

void BoxwrightEditor::resized() {
    const auto bounds = getLocalBounds();
    if (web_ != nullptr) web_->setBounds(bounds);
    fallback_.setBounds(bounds.reduced(24));
}

void BoxwrightEditor::bindControls() {
    auto& state = processor_.parameters();
    // One relay per parameter, named by the parameter ID (PARAMS.md §4): the page finds each control by that name.
    // ControlKind chooses the kind of relay, and that choice is tested against the parameter types the layout creates.
    for (std::size_t i = 0; i < kParamCount; ++i) {
        const char* id = kParamIds[i];
        juce::RangedAudioParameter* parameter = state.getParameter(id);
        jassert(parameter != nullptr);
        if (parameter == nullptr) continue;
        switch (controlKindFor(static_cast<ParamIndex>(i))) {
        case ControlKind::Slider: {
            auto relay = std::make_unique<juce::WebSliderRelay>(id);
            sliderAttachments_.push_back(std::make_unique<juce::WebSliderParameterAttachment>(*parameter, *relay));
            sliderRelays_.push_back(std::move(relay));
            break;
        }
        case ControlKind::ComboBox: {
            auto relay = std::make_unique<juce::WebComboBoxRelay>(id);
            comboAttachments_.push_back(std::make_unique<juce::WebComboBoxParameterAttachment>(*parameter, *relay));
            comboRelays_.push_back(std::move(relay));
            break;
        }
        case ControlKind::Toggle: {
            auto relay = std::make_unique<juce::WebToggleButtonRelay>(id);
            toggleAttachments_.push_back(std::make_unique<juce::WebToggleButtonParameterAttachment>(*parameter, *relay));
            toggleRelays_.push_back(std::move(relay));
            break;
        }
        }
    }
}

void BoxwrightEditor::createWebView() {
    using Browser = juce::WebBrowserComponent;

    // Native functions arrive on the message thread (PARAMS.md §4). The page comes from the bundle only: no allowed origin is
    // set, so no other origin reaches the resource provider or the native functions.
    // Windows: the default backend is the legacy IE control, which cannot serve the page from the resource provider (it
    // shows "cannot reach https://juce.backend"), so WebView2 is requested explicitly. WebView2 also needs a writable user
    // data folder; its default is next to the host's executable, which is read-only under Program Files.
    Browser::Options options = Browser::Options{}
                                   .withBackend(Browser::Options::Backend::webview2)
                                   .withWinWebView2Options(
                                       Browser::Options::WinWebView2{}.withUserDataFolder(
                                           juce::File::getSpecialLocation(juce::File::userApplicationDataDirectory)
                                               .getChildFile("Boxwright")
                                               .getChildFile("WebView2")))
                                   .withNativeIntegrationEnabled()
                                   .withResourceProvider(makeWebResourceProvider())
                                   .withNativeFunction("exportIr",
                                                       [this](const juce::Array<juce::var>& args, Completion completion) {
                                                           exportFromWeb(args, std::move(completion));
                                                       })
                                   .withNativeFunction("useTypicalSize",
                                                       [this](const juce::Array<juce::var>&, Completion completion) {
                                                           processor_.useTypicalSize();
                                                           completion(juce::var());
                                                       })
                                   .withNativeFunction("requestState",
                                                       [this](const juce::Array<juce::var>&, Completion completion) {
                                                           processor_.requestAllEvents();
                                                           completion(juce::var());
                                                       })
                                   .withNativeFunction("setMicPosition",
                                                       [this](const juce::Array<juce::var>& args, Completion completion) {
                                                           const juce::var request = args.isEmpty() ? juce::var() : args[0];
                                                           const auto x = numberField(request, "offsetX");
                                                           const auto y = numberField(request, "offsetY");
                                                           const auto distance = numberField(request, "distance");
                                                           // All three numbers or none: a partial request would move the
                                                           // microphone to a position the page did not choose.
                                                           if (x && y && distance) {
                                                               processor_.setMicPosition(static_cast<float>(*x),
                                                                                         static_cast<float>(*y),
                                                                                         static_cast<float>(*distance));
                                                           }
                                                           completion(juce::var());
                                                       });

    // The snapshot calls (PARAMS.md §4, §5). Store and recall name their slot in the request; toggle takes no slot.
    options = options
                  .withNativeFunction("storeSnapshot",
                                      [this](const juce::Array<juce::var>& args, Completion completion) {
                                          const auto slot = snapshotSlotField(args);
                                          completion(slot ? snapshotReply(processor_.storeSnapshot(*slot))
                                                          : unknownSnapshotSlotReply());
                                      })
                  .withNativeFunction("recallSnapshot",
                                      [this](const juce::Array<juce::var>& args, Completion completion) {
                                          const auto slot = snapshotSlotField(args);
                                          completion(slot ? snapshotReply(processor_.recallSnapshot(*slot))
                                                          : unknownSnapshotSlotReply());
                                      })
                  .withNativeFunction("toggleSnapshot",
                                      [this](const juce::Array<juce::var>&, Completion completion) {
                                          completion(snapshotReply(processor_.toggleSnapshot()));
                                      })
                  .withNativeFunction("loadPreset",
                                      [this](const juce::Array<juce::var>& args, Completion completion) {
                                          const auto index = presetIndexField(args);
                                          completion(index ? presetReply(processor_.loadPreset(*index))
                                                           : presetReply(PresetReply{false, -1, "Unknown cabinet preset."}));
                                      });

    for (auto& relay : sliderRelays_) options = options.withOptionsFrom(*relay);
    for (auto& relay : comboRelays_) options = options.withOptionsFrom(*relay);
    for (auto& relay : toggleRelays_) options = options.withOptionsFrom(*relay);

    if (!Browser::areOptionsSupported(options)) {
        fallback_.setText("The plugin window needs a system web view: WebKitGTK 4.1 on Linux, WebView2 on Windows or WKWebView "
                          "on macOS. The processor still runs.",
                          juce::dontSendNotification);
        fallback_.setJustificationType(juce::Justification::centred);
        addAndMakeVisible(fallback_);
        resized();
        return;
    }

    web_ = std::make_unique<Browser>(options);
    addAndMakeVisible(*web_);
    resized();
    web_->goToURL(Browser::getResourceProviderRoot());
}

void BoxwrightEditor::timerCallback() {
    pollExport();
    emitPendingEvents();
}

void BoxwrightEditor::emitPendingEvents() {
    // Without a page the events stay due. requestState asks for them again once the page is up.
    if (web_ == nullptr) return;
    for (const auto& event : processor_.takePendingEvents()) {
        web_->emitEventIfBrowserIsVisible(event.name, event.payload);
    }
}

void BoxwrightEditor::exportFromWeb(const juce::Array<juce::var>& args, Completion completion) {
    // One export at a time: a request made while the dialog is open or a file is being written is refused (PARAMS.md §4).
    if (dialogOpen_ || exportInFlight_) {
        completion(exportReply(false, {}, "an export is already running"));
        return;
    }
    const ExportOptions options = parseExportOptions(args.isEmpty() ? juce::var() : args[0]);
    if (const auto problem = BoxwrightProcessor::validateExportOptions(options)) {
        completion(exportReply(false, {}, *problem));
        return;
    }

    // The reply waits for the dialog and then for the export. The editor may be gone by the time the dialog closes, so the
    // callback reaches it through a SafePointer.
    exportCompletion_ = std::move(completion);
    dialogOpen_ = true;
    const juce::File suggested =
        juce::File::getSpecialLocation(juce::File::userDocumentsDirectory).getChildFile("boxwright-ir.wav");
    chooser_ = std::make_unique<juce::FileChooser>("Export impulse response", suggested, "*.wav", true, false, nullptr);
    chooser_->launchAsync(juce::FileBrowserComponent::saveMode | juce::FileBrowserComponent::warnAboutOverwriting,
                          [safe = juce::Component::SafePointer<BoxwrightEditor>(this), options](const juce::FileChooser& dialog) {
                              if (safe != nullptr) safe->exportChosen(dialog.getResult(), options);
                          });
}

void BoxwrightEditor::exportChosen(const juce::File& chosen, const ExportOptions& options) {
    dialogOpen_ = false;
    if (chosen.getFullPathName().isEmpty()) {
        completeExport(exportReply(false, {}, "cancelled"));
        return;
    }

    // The page always writes WAV (PARAMS.md §4), so the file gets its extension even when the dialog did not add one.
    const juce::File target = chosen.hasFileExtension(".wav") ? chosen : chosen.withFileExtension(".wav");
    const std::string path = target.getFullPathName().toStdString();

    // The export thread only writes the mailbox; the editor reads it on the timer, on the message thread.
    ExportDone done = [mailbox = exportMailbox_](const ExportResult& result) {
        std::lock_guard<std::mutex> lock(mailbox->mutex);
        mailbox->result = result;
    };
    std::string error;
    if (!processor_.startExport(options, path, std::move(done), error)) {
        completeExport(exportReply(false, path, error));
        return;
    }
    exportInFlight_ = true;
}

void BoxwrightEditor::pollExport() {
    if (!exportInFlight_) return;
    std::optional<ExportResult> finished;
    {
        std::lock_guard<std::mutex> lock(exportMailbox_->mutex);
        finished.swap(exportMailbox_->result);
    }
    if (finished) completeExport(exportReply(finished->ok, finished->path, finished->error));
}

void BoxwrightEditor::completeExport(const juce::var& result) {
    exportInFlight_ = false;
    if (!exportCompletion_) return;
    Completion completion = std::move(exportCompletion_);
    exportCompletion_ = nullptr;
    completion(result);
}

}  // namespace bw::plugin
