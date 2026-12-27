// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

/*!\file
 * \brief Provides seqan::pairwise_aligner::detail::priority_tag.
 * \author Rene Rahn <rahn AT molgen.mpg.de>
 */

#pragma once

#include <cstddef>

namespace seqan::pairwise_aligner
{
inline namespace v1
{
namespace detail {

template <size_t priority>
struct priority_tag : priority_tag<priority - 1>
{};

template <>
struct priority_tag<0>
{};

} // namespace detail
} // inline namespace v1
} // namespace seqan::pairwise_aligner
