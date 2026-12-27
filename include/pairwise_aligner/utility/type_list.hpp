// -----------------------------------------------------------------------------------------------------
// Copyright (c) 2006-2021, Knut Reinert & Freie Universität Berlin
// Copyright (c) 2016-2021, Knut Reinert & MPI für molekulare Genetik
// This file may be used, modified and/or redistributed under the terms of the 3-clause BSD-License
// shipped with this file and also available at: https://github.com/rrahn/pairwise_aligner/blob/master/LICENSE.md
// -----------------------------------------------------------------------------------------------------

/*!\file
 * \brief Provides seqan::pairwise_aligner::type_list and utility type traits.
 * \author Rene Rahn <rahn AT molgen.mpg.de>
 */

#pragma once

#include <cstddef>
#include <tuple>

namespace seqan::pairwise_aligner
{
inline namespace v1
{
template <typename...types>
struct type_list
{
    // Invoke the template metafunction with the type-list's elements
    // as arguments.
    template <template <typename...> typename function_t>
    using apply = function_t<types...>;
};

namespace detail {
template <typename ...types>
struct apply_type_list;

template <template <typename ...> typename list_t, typename ...types>
struct apply_type_list<list_t<types...>>
{
    template <template <typename...> typename function_t>
    using type = typename type_list<types...>::apply<function_t>;
};

} // namespace detail

template <template <typename...> typename function_t, typename list_t>
using apply_t = typename detail::apply_type_list<list_t>::type<function_t>;

template <typename... list_types>
struct concat_type_lists;

template <>
struct concat_type_lists<>
{
    using type = type_list<>;
};

template <typename list_type>
struct concat_type_lists<list_type>
{
    using type = list_type;
};

template <template <typename ...> typename first_list_t,
          template <typename ...> typename second_list_t,
          typename... first_list_types,
          typename... second_list_types>
struct concat_type_lists<first_list_t<first_list_types...>, second_list_t<second_list_types...>>
{
    using type = type_list<first_list_types..., second_list_types...>;
};

template <typename... list_types>
using concat_type_lists_t = typename concat_type_lists<list_types...>::type;

namespace detail
{
template <std::ptrdiff_t idx, typename... types>
using pack_at = std::tuple_element_t<static_cast<size_t>(idx), std::tuple<types...>>;

template <template <typename> typename pred_t, typename... types>
constexpr std::ptrdiff_t pack_find_if_impl() noexcept
{
    bool const matches[] = {static_cast<bool>(pred_t<types>::value)..., false};
    for (size_t i = 0; i < sizeof...(types); ++i) {
        if (matches[i]) return static_cast<std::ptrdiff_t>(i);
    }
    return -1;
}

template <template <typename> typename pred_t, typename... types>
inline constexpr std::ptrdiff_t pack_find_if = pack_find_if_impl<pred_t, types...>();
} // namespace detail

} // inline namespace v1
}  // namespace seqan::pairwise_aligner
