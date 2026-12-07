#pragma once
// BoxwrightEditor.hpp: the plugin window (PARAMS.md §4). It hosts the web UI from the resource bundle in a JUCE
// WebBrowserComponent and binds every parameter to a relay with an attachment. The editor only moves messages: parameter
// changes go through the attachments, events leave on a timer, and native functions run on the message thread, where the
// processor may be used.
#include <cstddef>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

#include <juce_gui_extra/juce_gui_extra.h>

#include "BoxwrightProcessor.hpp"
#include "Exporter.hpp"

namespace bw::plugin {

class BoxwrightEditor final : public juce::AudioProcessorEditor, private juce::Timer {
public:
    explicit BoxwrightEditor(BoxwrightProcessor& processor);
    ~BoxwrightEditor() override;

    void resized() override;

private:
    using Completion = juce::WebBrowserComponent::NativeFunctionCompletion;

    // The export thread writes its result here, and the timer on the message thread reads it. It is shared, so the export
    // thread never reaches into the editor.
    struct ExportMailbox {
        std::mutex mutex;
        std::optional<ExportResult> result;
    };

    void timerCallback() override;
    void bindControls();
    void createWebView();
    void emitPendingEvents();
    void exportFromWeb(const juce::Array<juce::var>& args, Completion completion);
    void exportChosen(const juce::File& chosen, const ExportOptions& options);
    void pollExport();
    void completeExport(const juce::var& result);

    BoxwrightProcessor& processor_;

    // Destruction runs in reverse declaration order, so each member outlives the members that refer to it: the attachments
    // refer to the relays and the parameters, and the web view refers to all of them through its native functions.
    std::vector<std::unique_ptr<juce::WebSliderRelay>> sliderRelays_;
    std::vector<std::unique_ptr<juce::WebComboBoxRelay>> comboRelays_;
    std::vector<std::unique_ptr<juce::WebToggleButtonRelay>> toggleRelays_;
    std::vector<std::unique_ptr<juce::WebSliderParameterAttachment>> sliderAttachments_;
    std::vector<std::unique_ptr<juce::WebComboBoxParameterAttachment>> comboAttachments_;
    std::vector<std::unique_ptr<juce::WebToggleButtonParameterAttachment>> toggleAttachments_;

    std::shared_ptr<ExportMailbox> exportMailbox_ = std::make_shared<ExportMailbox>();
    std::unique_ptr<juce::FileChooser> chooser_;
    bool dialogOpen_ = false;      // the save dialog is open
    bool exportInFlight_ = false;  // the processor is writing a file
    Completion exportCompletion_;  // answers the exportIr call that opened the dialog

    juce::Label fallback_;                            // shown instead of the page when the system has no web view
    std::unique_ptr<juce::WebBrowserComponent> web_;  // declared last, so it is destroyed first
};

}  // namespace bw::plugin
