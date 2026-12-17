#include <iostream>
#include <string>
#include <string_view>
#include <vector>
#include <Rcpp.h>
using namespace Rcpp;

using std::string;
using std::string_view;
using std::vector;

// whether two windows of equal length differ at no more than max_mismatches bases
inline bool windows_match(string_view s1, string_view s2, int max_mismatches) {
    int n_mismatches = 0;

    for (size_t i = 0; i < s1.length(); i++) {
        // N is an unknown base, so it does not match anything, even another N
        if (s1[i] != s2[i] || s1[i] == 'N') {
            n_mismatches++;
            // most windows do not match, so stopping early saves most of the work
            if (n_mismatches > max_mismatches) {
                return false;
            }
        }
    }

    return true;
}

// [[Rcpp::export]]
DataFrame compute_dotplot_data(String r_s1, String r_s2, int wsize, int step, int n_mismatches) {
    string const s1(r_s1.get_cstring());
    string const s2(r_s2.get_cstring());

    auto const s1_len = s1.length();
    auto const s2_len = s2.length();

    int const ncol = s1_len - wsize + 1;
    int const nrow = s2_len - wsize + 1;

    vector<int> x_coord;
    vector<int> y_coord;

    string_view s1_v(s1);
    string_view s2_v(s2);

    for (auto i = 0; i < ncol; i += step) {
        R_CheckUserInterrupt();
        auto sub_v1 = s1_v.substr(i, wsize);

        for (auto j = 0; j < nrow; j += step) {
            auto sub_v2 = s2_v.substr(j, wsize);

            if (windows_match(sub_v1, sub_v2, n_mismatches)) {
                x_coord.push_back(i);
                y_coord.push_back(j);
            }
        }
    }

    return DataFrame::create(
        Named("x") = x_coord,
        Named("y") = y_coord
    );
}

