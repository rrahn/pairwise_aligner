// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

/*!\file
 * \brief Provides a small slice helper for subrange slicing.
 * \author Rene Rahn <rahn AT molgen.mpg.de>
 */

#pragma once

#include <algorithm>
#include <iterator>
#include <ranges>

namespace seqan::pairwise_aligner
{
inline namespace v1
{
namespace detail
{

template <std::ranges::forward_range rng_t>
constexpr auto slice(rng_t && rng,
                     std::ranges::range_difference_t<rng_t> const begin_pos,
                     std::ranges::range_difference_t<rng_t> const end_pos)
{
    auto const len = std::ranges::distance(rng);
    auto const clamped_begin = std::clamp<decltype(len)>(begin_pos, 0, len);
    auto const clamped_end = std::clamp<decltype(len)>(end_pos, clamped_begin, len);

    if constexpr (std::ranges::random_access_range<rng_t>) {
        return std::ranges::subrange{std::ranges::begin(rng) + clamped_begin,
                                     std::ranges::begin(rng) + clamped_end};
    } else {
        auto first = std::ranges::next(std::ranges::begin(rng), clamped_begin);
        auto last = std::ranges::next(first, clamped_end - clamped_begin);
        return std::ranges::subrange{first, last};
    }
}

} // namespace detail
} // inline namespace v1
} // namespace seqan::pairwise_aligner
