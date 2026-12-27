// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

#pragma once

#include <benchmark/benchmark.h>

#include <algorithm>
#include <cstdint>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <pairwise_aligner/configuration/configure_aligner.hpp>

// ----------------------------------------------------------------------------
// Helper macro to define benchmark values
// ----------------------------------------------------------------------------

#define DEFINE_BENCHMARK_VALUES(name, ...)  \
static auto name = [](){ return aligner::benchmark::values{__VA_ARGS__}; }();

#define ALIGNER_BENCHMARK(name, type)  \
BENCHMARK_TEMPLATE_F(test, name##_##type, aligner::benchmark::fixture<&type>)(::benchmark::State & state) \
{ this->run(state); }

namespace aligner::benchmark
{

inline constexpr size_t sequence_size = 1000;

struct dna4_alphabet
{
    static constexpr std::string_view symbols{"ACGT"};
};

struct aa20_alphabet
{
    static constexpr std::string_view symbols{"ARNDCQEGHILKMFPSTWYV"};
};

struct method_global_tag
{};

struct method_local_tag
{};

inline std::vector<std::pair<std::string, std::string>> generate_sequence_pairs(std::string_view const symbols,
                                                                                size_t const len,
                                                                                size_t const count,
                                                                                size_t const variance = 0,
                                                                                unsigned const seed = 0)
{
    std::mt19937 gen{seed};
    std::uniform_int_distribution<size_t> sym_dist{0, symbols.size() - 1};
    std::uniform_int_distribution<size_t> len_dist{len > variance ? len - variance : 0, len + variance};

    auto make_seq = [&]() {
        std::string seq;
        seq.resize(len_dist(gen));
        std::ranges::generate(seq, [&]() { return symbols[sym_dist(gen)]; });
        return seq;
    };

    std::vector<std::pair<std::string, std::string>> pairs;
    pairs.reserve(count);
    for (size_t i = 0; i < count; ++i)
        pairs.emplace_back(make_seq(), make_seq());
    return pairs;
}

template <typename seq1_t, typename seq2_t>
inline uint64_t pairwise_cell_updates(seq1_t const & seq1, seq2_t const & seq2) noexcept
{
    return (static_cast<uint64_t>(std::ranges::size(seq1)) + 1)
         * (static_cast<uint64_t>(std::ranges::size(seq2)) + 1);
}

inline ::benchmark::Counter cell_updates_per_second(uint64_t const cell_updates) noexcept
{
    return ::benchmark::Counter(static_cast<double>(cell_updates),
                                ::benchmark::Counter::kIsIterationInvariantRate);
}

// ----------------------------------------------------------------------------
// Templatized fixture values.
// ----------------------------------------------------------------------------

template <typename configurator_t,
          typename method_tag_t,
          typename alphabet_t,
          typename one_vs_many_t = std::false_type>
struct values
{
    using alphabet_type = alphabet_t;

    configurator_t configurator;
    method_tag_t seqan_configurator{};
    alphabet_t alphabet{};
    one_vs_many_t one_vs_many{};

    size_t sequence_size_mean;
    size_t sequence_size_variance;
    size_t sequence_count;
};

// ----------------------------------------------------------------------------
// Helper struct to capture fixture values as template argument
// ----------------------------------------------------------------------------

template <auto _fixture>
struct fixture : public ::benchmark::Fixture
{
    using alphabet_type = typename std::remove_cvref_t<decltype(*_fixture)>::alphabet_type;

    constexpr auto GetParam() const noexcept -> decltype(*_fixture) const &
    {
        return *_fixture;
    }
};

// ----------------------------------------------------------------------------
// Benchmark fixture to generate values for each benchmark.
// ----------------------------------------------------------------------------

template <typename fixture_t>
class test : public fixture_t
{
public:
    using collection_t = std::vector<std::string>;

    std::unique_ptr<collection_t> _seq1_collection{};
    std::unique_ptr<collection_t> _seq2_collection{};

    using typename fixture_t::alphabet_type;
    using fixture_t::GetParam;

    static constexpr bool one_vs_many_v =
        std::remove_cvref_t<decltype(std::declval<fixture_t>().GetParam().one_vs_many)>::value;

    void SetUp([[maybe_unused]] ::benchmark::State & state) override
    {
        if (!_seq1_collection) {
            auto seq_collection_tmp = generate_sequence_pairs(alphabet_type::symbols,
                                                              GetParam().sequence_size_mean,
                                                              GetParam().sequence_count,
                                                              GetParam().sequence_size_variance);

            collection_t seq1_collection{};
            collection_t seq2_collection{};
            for (auto & [s1, s2] : seq_collection_tmp) {
                seq1_collection.emplace_back(std::move(s1));
                seq2_collection.emplace_back(std::move(s2));
            }

            _seq1_collection = std::make_unique<collection_t>(std::move(seq1_collection));
            _seq2_collection = std::make_unique<collection_t>(std::move(seq2_collection));
        }

        if (!_seq1_collection || !_seq2_collection)
            throw std::runtime_error{"Setting up the benchmark failed!"};
    }

    auto & sequence1() noexcept { return *_seq1_collection; }
    auto & sequence2() noexcept { return *_seq2_collection; }

public:
    void run(::benchmark::State & state) noexcept
    {
        auto aligner = seqan::pairwise_aligner::cfg::configure_aligner(GetParam().configurator);

        int32_t score{};

        if constexpr (one_vs_many_v) {
            for (auto _ : state)
                for (auto const & first_sequence : sequence1())
                    for (auto const & res : aligner.compute(first_sequence, sequence2()))
                        score += res.score();
        } else {
            for (auto _ : state)
                for (auto const & res : aligner.compute(sequence1(), sequence2()))
                    score += res.score();
        }

        uint64_t cell_updates{};
        if constexpr (one_vs_many_v) {
            for (auto const & first_sequence : sequence1())
                for (auto const & second_sequence : sequence2())
                    cell_updates += pairwise_cell_updates(first_sequence, second_sequence);
        } else {
            for (size_t i = 0; i < sequence1().size() && i < sequence2().size(); ++i)
                cell_updates += pairwise_cell_updates(sequence1()[i], sequence2()[i]);
        }

        state.counters["score"] = score;
        state.counters["cells"] = static_cast<double>(cell_updates);
        state.counters["CUPS"] = cell_updates_per_second(cell_updates);
    }
};

} // namespace aligner::benchmark

template <typename values_t>
using test = aligner::benchmark::test<values_t>;