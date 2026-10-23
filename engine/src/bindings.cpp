#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "crispr/engine.hpp"

namespace py = pybind11;

PYBIND11_MODULE(crispr_engine, m)
{
    m.doc() = "SeqAn3 bidirectional FM-index CRISPR-Cas9 off-target search engine";

    // C++ exceptions: std::invalid_argument -> ValueError, std::runtime_error -> RuntimeError (pybind11 defaults).

    m.def(
        "build_index",
        [](std::string const & fasta, std::string const & out_dir) {
            py::gil_scoped_release release; // long-running, pure C++
            crispr::Engine::build(fasta, out_dir);
        },
        py::arg("fasta"), py::arg("out_dir"),
        "Build index.fm + genome.bin from a FASTA file into out_dir.");

    m.def(
        "load_index",
        [](std::string const & index_dir) {
            py::gil_scoped_release release;
            crispr::Engine::instance(index_dir);
        },
        py::arg("index_dir"), "Load the index into memory (once per process; later calls are no-ops).");

    m.def(
        "search_offtargets",
        [](std::string const & query, int max_mismatch) {
            std::vector<crispr::OffTargetHit> hits;
            {
                py::gil_scoped_release release; // other Python threads run during the scan
                hits = crispr::Engine::instance().search(query, max_mismatch);
            }
            // GIL re-acquired here: safe to build Python objects.
            py::list out;
            for (auto const & h : hits)
            {
                py::dict d;
                d["chrom"]      = h.chrom;
                d["start"]      = h.start;
                d["end"]        = h.start + crispr::Engine::guide_length;
                d["strand"]     = std::string(1, h.strand);
                d["mismatches"] = static_cast<int>(h.mismatches);
                d["target"]     = h.target;
                d["pam"]        = h.pam;
                out.append(std::move(d));
            }
            return out;
        },
        py::arg("query"), py::arg("max_mismatch") = 3,
        "All 20-bp NGG-adjacent sites within max_mismatch (0-4) substitutions, both strands.\n"
        "Returns list of dicts {chrom,start,end,strand,mismatches,target,pam}; 0-based half-open.");
}
