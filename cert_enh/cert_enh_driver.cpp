// CERT added to BOA*enh+.
//
// Modified version (December 2026) of boa/boa_enh+_driver.cpp from the deposit of M. Colebrook, P.
// Maristany de las Casas and A. Sedeno-Noda (2026, doi 10.5281/zenodo.24461185), which modifies the
// code of S. Ahmadi, G. Tack, D. Harabor and P. Kilby (https://bitbucket.org/s-ahmadi/biobj, commit
// 195090052450). Changed by Rajeshwari B. S., Anubhav Kumar and Mohammed Sulaiman. Distributed
// under the GNU Affero General Public License version 3 (see LICENSE), without any warranty.
//
// Usage: cert_enh graph.gr source target (vertices numbered from 1).

#include "zoneprof.h"
#include "graph.h"
#include "biobj_search_cert_enh.h"
uint32_t *BP_OBEG;
bp_edge *BP_OUT;
uint32_t *BP_IBEG;
bp_rarc *BP_IN;
#include "zero_heuristic.h"
#include "read_gr.h"
#include <stdexcept>
int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: cert_enh graph.gr source target\n");
        return 2;
    }
    graph g, r;
    {
        pp_arcs A;
        pp_read_arcs(argv[1], A);
        pp_graph_stub(g, r, A.n, A.m);
        pp_build_csr(
            A, BP_OBEG, BP_OUT, BP_IBEG, BP_IN,
            [&](size_t k) { return bp_edge{A.ha[k], 0, A.a1[k], A.a2[k]}; },
            [&](size_t k) { return bp_rarc{A.ta[k], A.a1[k], A.a2[k]}; });
        A.release();
    }
    experiment exp;
    exp.alg_name = "CERT_enh+";
    exp.queue_type = "bucket";
    exp.map_name = argv[1];
    exp.path = false;
    size_t s = std::stoull(argv[2]), t = std::stoull(argv[3]);
    if (!s || !t || s > g.Num_vertices || t > g.Num_vertices)
        throw std::runtime_error("query endpoint out of range");
    exp.start = s - 1;
    exp.goal = t - 1;
    { CERT_ENH solver(&g, exp); }
    pp_graph_clear(g, r);
    return 0;
}
