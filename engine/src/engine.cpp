#include "crispr/engine.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <tuple>

#include <cereal/archives/binary.hpp>

#include <seqan3/alphabet/nucleotide/dna5.hpp>
#include <seqan3/io/sequence_file/input.hpp>
#include <seqan3/search/fm_index/bi_fm_index.hpp>
#include <seqan3/search/search.hpp>

namespace crispr
{
using Text      = std::vector<seqan3::dna5>;
using BiFmIndex = seqan3::bi_fm_index<seqan3::dna5, seqan3::text_layout::collection>;

namespace
{
constexpr char kMagic[8] = {'C', 'R', 'G', 'E', 'N', 'v', '0', '2'};

// Plain loops instead of range-view pipelines: no views::to / ranges::to / ADL pitfalls.
seqan3::dna5 to_dna5(char c)
{
    seqan3::dna5 d{};
    d.assign_char(c);
    return d;
}

Text revcomp(Text const & t)
{
    Text r;
    r.reserve(t.size());
    for (auto it = t.rbegin(); it != t.rend(); ++it)
        r.push_back(seqan3::complement(*it));
    return r;
}

std::string to_string(Text const & t, std::size_t from, std::size_t len)
{
    std::string s;
    s.reserve(len);
    for (std::size_t i = from; i < from + len; ++i)
        s.push_back(t[i].to_char());
    return s;
}

template <typename T>
void write_pod(std::ostream & os, T v)
{
    os.write(reinterpret_cast<char const *>(&v), sizeof(T));
}

template <typename T>
T read_pod(std::istream & is)
{
    T v{};
    is.read(reinterpret_cast<char *>(&v), sizeof(T));
    if (!is)
        throw std::runtime_error("genome.bin truncated");
    return v;
}
} // namespace

struct Engine::Impl
{
    BiFmIndex                index;
    std::vector<std::string> names;
    std::vector<Text>        genome; // kept in RAM for PAM lookup + exact Hamming verification
};

// ---------------------------------------------------------------- build
void Engine::build(std::filesystem::path const & fasta, std::filesystem::path const & out_dir)
{
    std::filesystem::create_directories(out_dir);

    std::vector<std::string> names;
    std::vector<Text>        texts;

    // dna5 reading: lower-case (soft-masked) -> upper case, IUPAC codes -> N.
    seqan3::sequence_file_input<seqan3::sequence_file_input_default_traits_dna> fin{fasta};
    for (auto & rec : fin)
    {
        std::string const id = rec.id();
        names.push_back(id.substr(0, id.find_first_of(" \t")));
        texts.emplace_back(std::move(rec.sequence()));
    }
    if (texts.empty())
        throw std::runtime_error("no sequences found in " + fasta.string());

    // 1) packed genome + contig names
    {
        std::ofstream os{out_dir / "genome.bin", std::ios::binary};
        if (!os)
            throw std::runtime_error("cannot write genome.bin");
        os.write(kMagic, sizeof(kMagic));
        write_pod<std::uint64_t>(os, texts.size());
        for (std::size_t i = 0; i < texts.size(); ++i)
        {
            write_pod<std::uint64_t>(os, names[i].size());
            os.write(names[i].data(), static_cast<std::streamsize>(names[i].size()));
            write_pod<std::uint64_t>(os, texts[i].size());
            std::string const buf = to_string(texts[i], 0, texts[i].size());
            os.write(buf.data(), static_cast<std::streamsize>(buf.size()));
        }
    }

    // 2) bidirectional FM index
    {
        BiFmIndex index{texts};
        std::ofstream os{out_dir / "index.fm", std::ios::binary};
        if (!os)
            throw std::runtime_error("cannot write index.fm");
        cereal::BinaryOutputArchive oarchive{os};
        oarchive(index);
    }
}

// ---------------------------------------------------------------- load
Engine::Engine(std::filesystem::path const & dir) : impl_{std::make_unique<Impl>()}
{
    {
        std::ifstream is{dir / "index.fm", std::ios::binary};
        if (!is)
            throw std::runtime_error("cannot open " + (dir / "index.fm").string());
        cereal::BinaryInputArchive iarchive{is};
        iarchive(impl_->index);
    }

    std::ifstream is{dir / "genome.bin", std::ios::binary};
    if (!is)
        throw std::runtime_error("cannot open " + (dir / "genome.bin").string());
    char magic[8];
    is.read(magic, 8);
    if (!is || !std::equal(magic, magic + 8, kMagic))
        throw std::runtime_error("bad genome.bin magic (rebuild the index)");

    auto const n = read_pod<std::uint64_t>(is);
    impl_->names.resize(n);
    impl_->genome.resize(n);
    for (std::uint64_t i = 0; i < n; ++i)
    {
        impl_->names[i].resize(read_pod<std::uint64_t>(is));
        is.read(impl_->names[i].data(), static_cast<std::streamsize>(impl_->names[i].size()));
        std::string buf(read_pod<std::uint64_t>(is), 'N');
        is.read(buf.data(), static_cast<std::streamsize>(buf.size()));
        if (!is)
            throw std::runtime_error("genome.bin truncated");
        impl_->genome[i].reserve(buf.size());
        for (char c : buf)
            impl_->genome[i].push_back(to_dna5(c));
    }
}

Engine::~Engine() = default;

Engine const & Engine::instance(std::filesystem::path const & index_dir)
{
    static std::mutex m;
    static std::unique_ptr<Engine> eng;
    std::lock_guard lock{m};
    if (!eng)
    {
        std::filesystem::path p = index_dir;
        if (p.empty())
        {
            char const * env = std::getenv("CRISPR_INDEX_DIR");
            if (!env)
                throw std::runtime_error("index not loaded: call load_index() or set CRISPR_INDEX_DIR");
            p = env;
        }
        eng = std::make_unique<Engine>(p); // on failure eng stays null -> next call retries
    }
    return *eng;
}

// ---------------------------------------------------------------- search
std::vector<OffTargetHit> Engine::search(std::string_view guide, int max_mismatch) const
{
    if (guide.size() != guide_length)
        throw std::invalid_argument("guide must be exactly 20 nt");
    if (max_mismatch < 0 || max_mismatch > hard_max_mismatch)
        throw std::invalid_argument("max_mismatch must be in [0, 4]");

    Text fwd;
    fwd.reserve(guide_length);
    for (char c : guide)
    {
        char const u = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (u != 'A' && u != 'C' && u != 'G' && u != 'T')
            throw std::invalid_argument("guide must match [ACGT]{20}");
        fwd.push_back(to_dna5(u));
    }
    Text const        rev = revcomp(fwd);
    std::vector<Text> queries;
    queries.push_back(fwd); // query id 0: '+' strand
    queries.push_back(rev); // query id 1: '-' strand

    // Substitutions only (Cas9 off-target model); indels excluded.
    // NOTE: SeqAn3 ships optimal search schemes for few errors; for 4 it may fall back to a slower scheme.
    namespace sc = seqan3::search_cfg;
    auto const k = static_cast<uint8_t>(max_mismatch);
    auto const cfg = sc::max_error_total{sc::error_count{k}} | sc::max_error_substitution{sc::error_count{k}}
                   | sc::max_error_insertion{sc::error_count{uint8_t{0}}}
                   | sc::max_error_deletion{sc::error_count{uint8_t{0}}} | sc::hit_all{};

    auto const N = to_dna5('N');
    auto const G = to_dna5('G');
    auto const C = to_dna5('C');

    std::vector<OffTargetHit> hits;
    for (auto && r : seqan3::search(queries, impl_->index, cfg))
    {
        std::size_t const qid = r.query_id();
        std::size_t const ref = r.reference_id();
        std::size_t const p   = r.reference_begin_position();
        Text const &      g   = impl_->genome[ref];
        bool const        plus = (qid == 0);
        Text const &      pat  = plus ? fwd : rev;

        if (p + guide_length > g.size())
            continue;

        // PAM NGG directly 3' of the protospacer ('+'); on '-' it is seen as CCN directly 5' of the window.
        if (plus)
        {
            if (p + guide_length + 3 > g.size())
                continue;
            if (g[p + guide_length + 1] != G || g[p + guide_length + 2] != G)
                continue;
        }
        else
        {
            if (p < 3)
                continue;
            if (g[p - 3] != C || g[p - 2] != C)
                continue;
        }

        // Exact verification; drop windows overlapping assembly gaps (N).
        int  mm    = 0;
        bool has_n = false;
        for (std::size_t i = 0; i < guide_length; ++i)
        {
            has_n = has_n || (g[p + i] == N);
            mm += (g[p + i] != pat[i]) ? 1 : 0;
        }
        if (has_n || mm > max_mismatch)
            continue;

        OffTargetHit h;
        h.chrom      = impl_->names[ref];
        h.start      = p;
        h.strand     = plus ? '+' : '-';
        h.mismatches = static_cast<std::uint8_t>(mm);
        if (plus)
        {
            h.target = to_string(g, p, guide_length);
            h.pam    = to_string(g, p + guide_length, 3);
        }
        else
        {
            Text const window(g.begin() + static_cast<std::ptrdiff_t>(p),
                              g.begin() + static_cast<std::ptrdiff_t>(p + guide_length));
            Text const upstream(g.begin() + static_cast<std::ptrdiff_t>(p - 3),
                                g.begin() + static_cast<std::ptrdiff_t>(p));
            Text const w = revcomp(window);
            Text const u = revcomp(upstream);
            h.target     = to_string(w, 0, w.size());
            h.pam        = to_string(u, 0, u.size());
        }
        hits.push_back(std::move(h));
    }

    std::sort(hits.begin(), hits.end(), [](OffTargetHit const & a, OffTargetHit const & b) {
        return std::tie(a.mismatches, a.chrom, a.start, a.strand) < std::tie(b.mismatches, b.chrom, b.start, b.strand);
    });
    hits.erase(std::unique(hits.begin(), hits.end(), [](OffTargetHit const & a, OffTargetHit const & b) {
        return std::tie(a.mismatches, a.chrom, a.start, a.strand) == std::tie(b.mismatches, b.chrom, b.start, b.strand);
    }), hits.end());
    return hits;
}

} // namespace crispr
