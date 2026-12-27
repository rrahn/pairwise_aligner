// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

/*!\file
 * \brief Provides lazy template instantiation helpers.
 * \author Rene Rahn <rahn AT molgen.mpg.de>
 */

#pragma once

#include <type_traits>

namespace seqan::pairwise_aligner
{
inline namespace v1
{
namespace detail
{

template <template <typename...> typename template_t, typename... spec_t>
struct lazy
{};

template <typename t>
struct instantiate : std::type_identity<t>
{};

template <template <typename...> typename template_t, typename... spec_t>
struct instantiate<lazy<template_t, spec_t...>>
{
    using type = template_t<spec_t...>;
};

template <bool decision, typename on_true_t, typename on_false_t>
struct lazy_conditional : std::conditional<decision, on_true_t, on_false_t>
{};

template <bool decision, typename on_true_t, typename on_false_t>
using lazy_conditional_t = typename instantiate<typename lazy_conditional<decision, on_true_t, on_false_t>::type>::type;

} // namespace detail
} // inline namespace v1
} // namespace seqan::pairwise_aligner
