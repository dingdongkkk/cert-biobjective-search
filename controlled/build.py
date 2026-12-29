"""Build the solvers of the controlled study: BOA*enh+ with switchable certificates, and BDA+.

  python3 build.py DEPOSIT BIOBJ_SRC

DEPOSIT is the unpacked deposit 10.5281/zenodo.24461185, BIOBJ_SRC the src folder of
https://bitbucket.org/s-ahmadi/biobj at commit 195090052450. Creates ./host, ./lex and ./lifo.
"""

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

NOTICE = "// Modified in December 2026 to add certificates (cert.hpp). GNU AGPL v3.0. Cost fronts only.\n"

# Changes to the search of BOA*enh+: (old text, new text)
PATCHES = [
    ("madvise(p,bytes,MADV_HUGEPAGE);", ""),
    ("template <class H>\nclass BOA_PP", '#include "cert.hpp"\ntemplate <class H>\nclass BOA_PP'),
    ("private:\n    cost_t", "private:\n    Portfolio cert; unsigned long long expanded_count=0;\n    cost_t"),
    (
        "wall_stamp timing_search_begin",
        "cert.init(G->Num_vertices,exp.start,exp.goal,{h1_f[exp.start],ub2_f[exp.start]},"
        "{ub1_f[exp.start],h2_f[exp.start]});\n        wall_stamp timing_search_begin",
    ),
    (
        "cv.gmin=g2;",
        "if(cert.prune(Lv,f1-cv.h1,g2,f1,(uint64_t)g2+cv.h2,sub)) continue;\n"
        "            ++expanded_count;\n            cv.gmin=g2;",
    ),
    (
        "wall_stamp timing_end",
        "std::vector<std::pair<cost_t,cost_t>> front;\n"
        "        for(auto &x:S) front.emplace_back(x.f1, x.g2+ub2_f[x.v]);\n"
        "        cert.merge(front);\n        wall_stamp timing_end",
    ),
    (
        "            std::vector<std::pair<cost_t,cost_t>> front;\n"
        "            for(auto &x:S) front.emplace_back(x.f1, x.g2+ub2_f[x.v]);",
        '            fprintf(stderr,"expansions=%llu built=%zu\\n",expanded_count,cert.bounds.size());',
    ),
]


def build_host(deposit, source):
    for line in (deposit / "boa" / "UPSTREAM.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != digest:
            sys.exit(f"{name} is not the expected version")

    work = Path("build")
    shutil.copytree(source, work, dirs_exist_ok=True)
    shutil.copytree(deposit / "boa", work, dirs_exist_ok=True)
    shutil.copy(Path(__file__).with_name("cert.hpp"), work)
    header = work / "search" / "biobj_search_boa_enh+.h"
    text = header.read_text()
    for old, new in PATCHES:
        assert old in text, old
        text = text.replace(old, new)
    header.write_text(NOTICE + text)

    flags = "-std=c++17 -O3 -DNDEBUG -DPATH -DPP_SETUP=1 -DPP_LAZYINIT=1".split()
    folders = [f"-I{d}" for d in (".", "sys", "heuristics", "util", "search", "domains", deposit / "tools")]
    subprocess.run(["clang++", *flags, *folders, "boa_enh+_driver.cpp", "-o", "../host"], cwd=work, check=True)


def build_bda(deposit):
    for queue, name in ((5, "lex"), (0, "lifo")):
        flags = ["-O3", "-pthread", "-DBDA_SLOT64=1", f"-DBDA_QUEUE={queue}", "-DBDA_HUGE=0"]
        command = ["clang", *flags, f"-I{deposit / 'tools'}", str(deposit / "bda" / "bdapp.c"), "-o", name]
        subprocess.run(command, check=True)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    deposit, source = (Path(p).resolve() for p in sys.argv[1:])
    build_host(deposit, source)
    build_bda(deposit)
