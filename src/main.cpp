// Exact bi-objective shortest paths: BOA* and CERT.
// Usage: certmos COMMAND ARGUMENTS...   (the arguments are described above each cmd_ function)

#include <cstdio>
#include <map>
#include <string>

#include "cmd_certificates.hpp"
#include "cmd_check.hpp"
#include "cmd_deferred.hpp"
#include "cmd_shared.hpp"
#include "cmd_static.hpp"

int main(int argc, char **argv) {
    const map<string, pair<int, int (*)(int, char **)>> commands = {
        // name, number of required arguments, function
        {"static", {5, cmd_static}},       {"deferred", {5, cmd_deferred}},
        {"incremental", {5, cmd_inc}},     {"race", {3, cmd_race}},
        {"amortized", {4, cmd_amortized}}, {"dynamic", {8, cmd_dynamic}},
        {"one-to-all", {3, cmd_bda}},      {"place", {4, cmd_place}},
        {"landmarks", {5, cmd_lm}},        {"selftest", {2, cmd_selftest}},
        {"qtest", {2, cmd_qtest}},         {"profile", {4, cmd_prof}},
    };
    auto it = argc > 1 ? commands.find(argv[1]) : commands.end();
    if (it == commands.end() || argc - 2 < it->second.first) {
        fprintf(stderr, "usage: certmos COMMAND ARGUMENTS...\ncommands:");
        for (auto &c : commands) fprintf(stderr, " %s", c.first.c_str());
        fprintf(stderr, "\nThe arguments of each command are listed in README.md.\n");
        return 1;
    }
    return it->second.second(argc, argv);
}
