// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

#include <benchmark/benchmark.h>

#include <ranges>
#include <string_view>


#include <pairwise_aligner/configuration/configure_aligner.hpp>
#include <pairwise_aligner/configuration/method_local.hpp>
#include <pairwise_aligner/configuration/score_model_unitary.hpp>
#include <pairwise_aligner/configuration/gap_model_affine.hpp>

#include "alignment_benchmark_fixture.hpp"

void alignment_global_affine(benchmark::State & state)
{
    size_t sequence_length = aligner::benchmark::sequence_size;
    auto [seq1, seq2] = aligner::benchmark::generate_sequence_pairs(aligner::benchmark::dna4_alphabet::symbols, sequence_length, 1, 0)[0];

    namespace pa = seqan::pairwise_aligner;

    auto aligner = pa::cfg::configure_aligner(
        pa::cfg::method_local(
            pa::cfg::gap_model_affine(
                pa::cfg::score_model_unitary(4, -5),
                -10, -1
            )
        )
    );
    int32_t score{};

    for (auto _ : state)
        score += aligner.compute(seq1, seq2).score();

    state.counters["score"] = score;
    auto const cell_updates = aligner::benchmark::pairwise_cell_updates(seq1, seq2);
    state.counters["cells"] = static_cast<double>(cell_updates);
    state.counters["CUPS"] = aligner::benchmark::cell_updates_per_second(cell_updates);
}

BENCHMARK(alignment_global_affine);

BENCHMARK_MAIN();
