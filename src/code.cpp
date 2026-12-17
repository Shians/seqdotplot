#include <algorithm>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

using std::string;
using std::string_view;
using std::vector;

// the largest step for which sliding is used. Sliding visits every window
// whatever the step, so at larger steps it is cheaper to compare windows directly
int const MAX_SLIDING_STEP = 4;

struct Matches {
    vector<int> x;
    vector<int> y;

    void add(int x_pos, int y_pos) {
        x.push_back(x_pos);
        y.push_back(y_pos);
    }
};

// whether two windows of equal length differ at no more than max_mismatches bases
inline bool windows_match(string_view s1, string_view s2, int max_mismatches) {
    int n_mismatches = 0;

    for (size_t i = 0; i < s1.length(); i++) {
        if (s1[i] != s2[i]) {
            n_mismatches++;
            // most windows do not match, so stopping early saves most of the work
            if (n_mismatches > max_mismatches) {
                return false;
            }
        }
    }

    return true;
}

// compare each pair of windows on the step grid separately
void compare_windows(string_view s1, string_view s2, int ncol, int nrow,
                     int wsize, int step, int max_mismatches, Matches &matches) {
    for (int x = 0; x < ncol; x += step) {
        R_CheckUserInterrupt();
        auto const window = s1.substr(x, wsize);

        for (int y = 0; y < nrow; y += step) {
            if (windows_match(window, s2.substr(y, wsize), max_mismatches)) {
                matches.add(x, y);
            }
        }
    }
}

// Windows (x, y) and (x + 1, y + 1) share all but one pair of bases, so the
// mismatch count of the second is that of the first, less the pair that leaves
// plus the pair that enters. The cost per window does not depend on wsize.
//
// All diagonals are advanced together, one x at a time, so that the compiler can
// vectorise the update. Count must be unsigned and able to hold wsize; smaller
// types let more counts be updated at once.
template <typename Count>
void slide_windows(string_view s1, string_view s2, int ncol, int nrow,
                   int wsize, int step, int max_mismatches, Matches &matches) {
    // The counts for x start at index ncol - 1 - x. Moving the start back by one
    // for each x keeps every diagonal in the same element.
    vector<Count> storage(static_cast<size_t>(ncol) + nrow);
    Count *counts = storage.data() + ncol - 1;
    Count const limit = max_mismatches;

    auto const add_if_match = [&](int x, int y) {
        if (counts[y] <= limit && y % step == 0) {
            matches.add(x, y);
        }
    };

    // count the windows at x = 0 in full
    for (int i = 0; i < wsize; i++) {
        char const base = s1[i];
        char const *bases = s2.data() + i;
        for (int y = 0; y < nrow; y++) {
            counts[y] += base != bases[y];
        }
    }
    for (int y = 0; y < nrow; y++) {
        add_if_match(0, y);
    }

    // a fixed block size helps compilers to vectorise
    int const block_size = 64;

    for (int x = 1; x < ncol; x++) {
        R_CheckUserInterrupt();
        counts--;
        bool const on_grid = x % step == 0;

        // y = 0 starts a new diagonal, so is counted in full
        counts[0] = 0;
        for (int i = 0; i < wsize; i++) {
            counts[0] += s1[x + i] != s2[i];
        }
        if (on_grid) {
            add_if_match(x, 0);
        }

        char const leaving = s1[x - 1];
        char const entering = s1[x + wsize - 1];
        // the pair leaving (x - 1, y - 1) is at y - 1, and the one entering at
        // y + wsize - 1
        char const *bases = s2.data();

        int y = 1;
        for (; y <= nrow - block_size; y += block_size) {
            Count *block = counts + y;
            char const *block_leaving = bases + y - 1;
            char const *block_entering = bases + y + wsize - 1;
            Count any_match = 0;

            for (int i = 0; i < block_size; i++) {
                Count const count = block[i]
                    + static_cast<Count>(entering != block_entering[i])
                    - static_cast<Count>(leaving != block_leaving[i]);
                block[i] = count;
                any_match |= static_cast<Count>(count <= limit);
            }

            if (any_match && on_grid) {
                for (int i = 0; i < block_size; i++) {
                    add_if_match(x, y + i);
                }
            }
        }

        for (; y < nrow; y++) {
            counts[y] += static_cast<Count>(entering != bases[y + wsize - 1])
                - static_cast<Count>(leaving != bases[y - 1]);
            if (on_grid) {
                add_if_match(x, y);
            }
        }
    }
}

// [[Rcpp::export]]
DataFrame compute_dotplot_data(String r_s1, String r_s2, int wsize, int step, int n_mismatches) {
    string const s1(r_s1.get_cstring());
    string s2(r_s2.get_cstring());

    // N is an unknown base, so it must not match anything, even another N. Using
    // a different symbol for it in one sequence gives that without a special case.
    std::replace(s2.begin(), s2.end(), 'N', '*');

    int const ncol = static_cast<int>(s1.length()) - wsize + 1;
    int const nrow = static_cast<int>(s2.length()) - wsize + 1;

    Matches matches;

    if (ncol > 0 && nrow > 0) {
        auto find_matches = compare_windows;
        if (step <= MAX_SLIDING_STEP) {
            if (wsize <= std::numeric_limits<uint8_t>::max()) {
                find_matches = slide_windows<uint8_t>;
            } else if (wsize <= std::numeric_limits<uint16_t>::max()) {
                find_matches = slide_windows<uint16_t>;
            } else {
                find_matches = slide_windows<uint32_t>;
            }
        }
        find_matches(s1, s2, ncol, nrow, wsize, step, n_mismatches, matches);
    }

    return DataFrame::create(
        Named("x") = matches.x,
        Named("y") = matches.y
    );
}
