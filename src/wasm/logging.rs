//! Browser logging: one `log::Log` that writes each record to the console by level, so ska's
//! `log::info!` lines, shared with the native build, also reach the browser.

use wasm_bindgen::prelude::*;

/// Writes log records to the browser console; it holds no state.
struct ConsoleLogger;

/// The logger installed by [`init`].
static LOGGER: ConsoleLogger = ConsoleLogger;

impl log::Log for ConsoleLogger {
    fn enabled(&self, metadata: &log::Metadata) -> bool {
        metadata.level() <= log::max_level()
    }

    fn log(&self, record: &log::Record) {
        if !self.enabled(record.metadata()) {
            return;
        }
        let line = format!("[{} {}] {}", record.level(), record.target(), record.args());
        match record.level() {
            log::Level::Error => console_error(&line),
            log::Level::Warn => console_warn(&line),
            _ => console_log(&line),
        }
    }

    /// Console lines are written as they are logged.
    fn flush(&self) {}
}

/// Installs the console logger at `Info`, as `logw` printed everything. Every JS entry point
/// calls it; calls after the first only set the level again.
pub(crate) fn init() {
    let _ = log::set_logger(&LOGGER);
    log::set_max_level(log::LevelFilter::Info);
}

#[wasm_bindgen]
extern "C" {
    /// The browser's `console.log`.
    #[wasm_bindgen(js_namespace = console, js_name = log)]
    fn console_log(s: &str);
    /// The browser's `console.warn`.
    #[wasm_bindgen(js_namespace = console, js_name = warn)]
    fn console_warn(s: &str);
    /// The browser's `console.error`.
    #[wasm_bindgen(js_namespace = console, js_name = error)]
    fn console_error(s: &str);
}
