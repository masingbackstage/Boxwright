// bridge.js: the only module that talks to the host.
//
// Inside the plugin (window.__JUCE__ exists) it loads JUCE's own helper, which the plugin shell serves
// at ./juce/index.js (not vendored here), and uses the objects that helper exposes. In a plain browser
// it loads mock.js, which implements the same surface, so the rest of the UI cannot tell them apart.
//
// Surface (identical in both backends):
//   getSliderState(id)    → SliderState:   properties {start,end,skew,numSteps,…}, getNormalisedValue(),
//                                          getScaledValue(), setNormalisedValue(n), sliderDragStarted(),
//                                          sliderDragEnded(), valueChangedEvent, propertiesChangedEvent
//   getComboBoxState(id)  → ComboBoxState: properties.choices, getChoiceIndex(), setChoiceIndex(i),
//                                          valueChangedEvent, propertiesChangedEvent
//   getToggleState(id)    → ToggleState:   getValue(), setValue(b), valueChangedEvent, propertiesChangedEvent
//       ListenerList: addListener(fn) → id, removeListener(id). Callbacks get no argument; read the state.
//   nativeFunction(name)  → (...args) => Promise<result>
//   onEvent(name, fn)     → unsubscribe()   (C++ → JS events: diagnostics, ir, geometry, status)
//
// JUCE mapping (juce/index.js, JUCE 8):
//   getSliderState / getComboBoxState / getToggleState / getNativeFunction → same-named exports
//   onEvent → window.__JUCE__.backend.addEventListener(name, fn) returns a token [name, id];
//             window.__JUCE__.backend.removeEventListener(token) removes it.
//
// Note: juce/index.js imports ./check_native_interop.js, so the shell must serve that file as well.

function hostPresent() {
  return typeof window !== "undefined" && typeof window.__JUCE__ === "object" && window.__JUCE__ !== null;
}

function wrap(impl, kind, label) {
  return {
    kind,
    label,
    getSliderState: (id) => impl.getSliderState(id),
    getComboBoxState: (id) => impl.getComboBoxState(id),
    getToggleState: (id) => impl.getToggleState(id),
    nativeFunction: (name) => impl.getNativeFunction(name),
    onEvent(name, fn) {
      const token = impl.addEventListener(name, fn);
      return () => impl.removeEventListener(token);
    },
    debug: impl.debug ?? null,
  };
}

async function createMockBridge(reason) {
  const { createMockBackend } = await import("./mock.js");
  const label = reason ? `MOCK BACKEND · ${reason}` : "MOCK BACKEND";
  return wrap(createMockBackend(), "mock", label);
}

export async function createBridge() {
  if (!hostPresent()) return createMockBridge(null);

  try {
    const juce = await import("./juce/index.js");
    const impl = {
      getSliderState: (id) => juce.getSliderState(id),
      getComboBoxState: (id) => juce.getComboBoxState(id),
      getToggleState: (id) => juce.getToggleState(id),
      getNativeFunction: (name) => juce.getNativeFunction(name),
      // Look up window.__JUCE__.backend when it is used. JUCE's injected script creates it
      // (juce_WebBrowserComponent.cpp); juce/index.js does not.
      addEventListener: (name, fn) => window.__JUCE__.backend.addEventListener(name, fn),
      removeEventListener: (token) => window.__JUCE__.backend.removeEventListener(token),
    };
    return wrap(impl, "juce", "Plugin host");
  } catch (err) {
    // Do not pretend the host is connected: keep the UI usable on the mock and say why.
    console.error("Boxwright: host bridge failed to load, falling back to the mock backend", err);
    return createMockBridge(`host bridge failed: ${err && err.message ? err.message : err}`);
  }
}
