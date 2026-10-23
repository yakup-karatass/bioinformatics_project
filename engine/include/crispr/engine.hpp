#pragma once
// CRISPR-Cas9 off-target search engine (SeqAn3 bidirectional FM-Index).
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace crispr
{

struct OffTargetHit
{
    std::string chrom;         // contig name as in the FASTA header (first token)
    std::uint64_t start;       // 0-based start of the 20-bp protospacer on the forward strand
    char strand;               // '+' or '-'
    std::uint8_t mismatches;   // Hamming distance to the guide (0..max_mismatch)
    std::string target;        // protospacer in guide orientation (5'->3')
    std::string pam;           // PAM in guide orientation (5'->3'), always N-G-G
};

class Engine
{
public:
    static constexpr std::size_t guide_length = 20;
    static constexpr int         hard_max_mismatch = 4;

    /// Build FM-index + packed genome from a (multi-)FASTA and write them into `out_dir`.
    /// RAM: ~10-20 bytes per base at build time => chr22 (51 Mb) ~1 GB; full GRCh38 needs 100+ GB.
    static void build(std::filesystem::path const & fasta, std::filesystem::path const & out_dir);

    /// Load a previously built index (index.fm + genome.bin) from `index_dir`.
    explicit Engine(std::filesystem::path const & index_dir);
    ~Engine();
    Engine(Engine const &) = delete;
    Engine & operator=(Engine const &) = delete;

    /// Thread-safe, read-only search. Throws std::invalid_argument on bad input.
    std::vector<OffTargetHit> search(std::string_view guide, int max_mismatch) const;

    /// Process-wide lazily-loaded singleton (path from `index_dir`, or $CRISPR_INDEX_DIR).
    static Engine const & instance(std::filesystem::path const & index_dir = {});

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace crispr
