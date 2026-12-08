// Digitized on-axis curve: reading and cleaning (MODEL §3.5 input). Parsing is delegated to io::readCsv.
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "boxwright/fit/fit.hpp"
#include "boxwright/io/wav.hpp"

namespace bw::fit {

Measurement cleanMeasurement(const std::vector<std::vector<double>>& rows, const std::string& origin) {
    if (rows.empty()) throw std::runtime_error(origin + ": no data rows (expected frequency_Hz and level_dB_SPL)");
    struct Point {
        double f;
        double levelDb;
    };
    std::vector<Point> pts;
    pts.reserve(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::string where = origin + ": row " + std::to_string(i + 1);
        const std::vector<double>& r = rows[i];
        if (r.size() != 2)
            throw std::runtime_error(where + " has " + std::to_string(r.size()) +
                                     " columns; expected frequency_Hz and level_dB_SPL");
        if (!std::isfinite(r[0]) || !(r[0] > 0.0))
            throw std::runtime_error(where + ": frequency must be a positive number of Hz");
        if (!std::isfinite(r[1])) throw std::runtime_error(where + ": level must be a finite number of dB SPL");
        pts.push_back(Point{r[0], r[1]});
    }
    // Unsorted rows are allowed; the order of equal frequencies does not matter because their levels are averaged.
    std::stable_sort(pts.begin(), pts.end(), [](const Point& a, const Point& b) { return a.f < b.f; });

    Measurement m;
    m.rowsRead = rows.size();
    for (std::size_t i = 0; i < pts.size();) {
        std::size_t j = i;
        double sum = 0.0;
        while (j < pts.size() && pts[j].f == pts[i].f) {
            sum += pts[j].levelDb;
            ++j;
        }
        const std::size_t count = j - i;
        m.frequency.push_back(pts[i].f);
        m.levelDb.push_back(sum / static_cast<double>(count));
        m.duplicatesMerged += count - 1;
        i = j;
    }
    if (m.frequency.size() < 2) throw std::runtime_error(origin + ": at least two distinct frequencies are needed");
    return m;
}

Measurement readMeasurementCsv(const std::string& path) {
    // io::readCsv throws with the file name for an unreadable file or a non-numeric field.
    const std::vector<std::vector<double>> rows = io::readCsv(path);
    return cleanMeasurement(rows, path);
}

} // namespace bw::fit
