#pragma once

// Helpers shared by the command-line programs.

#include <map>
#include <sstream>

#include "deferred.hpp"

static vector<int> parse_ints(const string &list) {
    vector<int> out;
    stringstream ss(list);
    for (string item; getline(ss, item, ',');) out.push_back(stoi(item));
    return out;
}

static vector<double> parse_doubles(const string &list) {
    vector<double> out;
    stringstream ss(list);
    for (string item; getline(ss, item, ',');) out.push_back(stod(item));
    return out;
}

// Run f until 0.05 s have passed, at most 7 times, and return the median time.
template <class F>
static double median_time(F f) {
    vector<double> times;
    double total = 0;
    do {
        auto start = chrono::steady_clock::now();
        f();
        times.push_back(secs(start));
        total += times.back();
    } while (total < 0.05 && times.size() < 7);
    sort(times.begin(), times.end());
    return times[times.size() / 2];
}

// Mean cost of an arc under each objective, used to put the two costs on one scale.
static pair<double, double> mean_costs(const Graph &G) {
    double m1 = 0, m2 = 0;
    for (int e = 0; e < G.m; e++) {
        m1 += G.c1[e];
        m2 += G.c2[e];
    }
    return {m1 / G.m, m2 / G.m};
}
