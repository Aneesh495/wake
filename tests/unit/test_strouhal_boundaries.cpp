#include "wake/forces/strouhal_analyzer.hpp"
#include "wake/core/constants.hpp"
#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

using namespace wake;

int main() {
    StrouhalAnalyzer analyzer;
    std::vector<real_t> signal(128);
    for (std::size_t i = 0; i < signal.size(); ++i) {
        signal[i] = std::sin(TWO_PI * 8.0f * static_cast<real_t>(i) / 128.0f);
    }
    assert(std::abs(analyzer.analyze_frequency(signal, 1.0f) - 0.0625f) < 0.001f);
    assert(!analyzer.power_spectrum().empty());
    assert(analyzer.analyze_frequency(std::vector<real_t>(128, 3.0f), 1.0f) == 0.0f);
    assert(analyzer.analyze_frequency(signal, 1.0f) > 0.0f);
    assert(analyzer.analyze_frequency(signal, std::numeric_limits<real_t>::quiet_NaN()) == 0.0f);
    assert(analyzer.power_spectrum().empty() && analyzer.frequencies().empty());
    assert(analyzer.analyze_frequency(signal, 1.0f) > 0.0f);
    signal[5] = std::numeric_limits<real_t>::infinity();
    assert(analyzer.analyze_frequency(signal, 1.0f) == 0.0f);
    assert(analyzer.power_spectrum().empty() && analyzer.frequencies().empty());

    // The bounded FFT only sees the first 4096 samples; later samples must
    // not shift its DC estimate or invent a frequency for a flat prefix.
    std::vector<real_t> long_signal(8192, 2.0f);
    for (std::size_t i = 4096; i < long_signal.size(); ++i) long_signal[i] = 100.0f;
    assert(analyzer.analyze_frequency(long_signal, 1.0f) == 0.0f);
    return 0;
}
