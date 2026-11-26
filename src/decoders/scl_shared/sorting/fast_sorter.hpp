#pragma once

#include <algorithm>
#include <vector>
#include <cstdint>

//
// ============================================================
//  Comparateur inline
// ============================================================
//
template <typename T>
struct ScoreGreater
{
    constexpr bool operator()(const T &a, const T &b) const noexcept {
        return a.n_score > b.n_score;
    }
};

//
// ============================================================
//  Compare-and-swap
// ============================================================
//
template <typename T, typename Cmp>
inline void cas(T *a, int i, int j, Cmp cmp) noexcept
{
    // swap uniquement si a[j] > a[i]
    if (cmp(a[j], a[i]))
    {
        T tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
    }
}

//
// ============================================================
//  Sorting network implementation
// ============================================================
//
template <int Size>
struct sorting_network_impl;

//
// ============================================================
//  API utilisateur
// ============================================================
//
template <int Size, typename T, typename Cmp>
inline void sorting_network(T *a, Cmp cmp) noexcept
{
    sorting_network_impl<Size>::sort(a, cmp);
}
//
// ============================================================
//  N = 2
// ============================================================
//
template <> struct sorting_network_impl<2>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
    }
};
//
// ============================================================
//  N = 3
// ============================================================
//
template <> struct sorting_network_impl<3>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};
//
// ============================================================
//  N = 4
// ============================================================
//
template <> struct sorting_network_impl<4>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
        cas(a,2,3,cmp);
        cas(a,0,2,cmp);
        cas(a,1,3,cmp);
        cas(a,1,2,cmp);
    }
};
//
// ============================================================
//  N = 5
// ============================================================
//
template <> struct sorting_network_impl<5>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
        cas(a,2,3,cmp);
        cas(a,0,2,cmp);
        cas(a,1,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,4,cmp);
        cas(a,1,4,cmp);
        cas(a,2,4,cmp);
        cas(a,3,4,cmp);
    }
};
//
// ============================================================
//  N = 6
// ============================================================
//
template <> struct sorting_network_impl<6>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
        cas(a,2,3,cmp);
        cas(a,4,5,cmp);
        cas(a,0,2,cmp);
        cas(a,1,3,cmp);
        cas(a,1,2,cmp);
        cas(a,3,4,cmp);
        cas(a,0,1,cmp);
        cas(a,2,3,cmp);
        cas(a,4,5,cmp);
        cas(a,1,2,cmp);
        cas(a,3,4,cmp);
    }
};
//
// ============================================================
//  N = 7
// ============================================================
//
template <> struct sorting_network_impl<7>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp);
        cas(a,2,3,cmp);
        cas(a,4,5,cmp);
        cas(a,0,2,cmp);
        cas(a,1,3,cmp);
        cas(a,4,6,cmp);
        cas(a,1,2,cmp);
        cas(a,5,6,cmp);
        cas(a,0,4,cmp);
        cas(a,1,5,cmp);
        cas(a,2,6,cmp);
        cas(a,1,4,cmp);
        cas(a,3,6,cmp);
        cas(a,2,4,cmp);
        cas(a,3,5,cmp);
        cas(a,3,4,cmp);
    }
};
//
// ============================================================
//  N = 8
//  Réseau complet optimal
// ============================================================
//
template <> struct sorting_network_impl<8>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        cas(a,0,1,cmp); cas(a,2,3,cmp);
        cas(a,4,5,cmp); cas(a,6,7,cmp);
        cas(a,0,2,cmp); cas(a,1,3,cmp);
        cas(a,4,6,cmp); cas(a,5,7,cmp);
        cas(a,1,2,cmp); cas(a,5,6,cmp);
        cas(a,0,4,cmp); cas(a,3,7,cmp);
        cas(a,1,5,cmp); cas(a,2,6,cmp);
        cas(a,1,4,cmp); cas(a,3,6,cmp);
        cas(a,2,4,cmp); cas(a,3,5,cmp);
        cas(a,3,4,cmp);
    }
};

//
// ============================================================
//  N = 9
//  On pousse seulement le plus petit vers la fin.
// ============================================================
//
template <> struct sorting_network_impl<9>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<8>::sort(a, cmp);
        cas(a,7,8,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};

//
// ============================================================
//  N = 10
// ============================================================
//
template <> struct sorting_network_impl<10>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<8>::sort(a, cmp);
        cas(a,7,8,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
        cas(a,7,9,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};

//
// ============================================================
//  N = 11
// ============================================================
//
template <> struct sorting_network_impl<11>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<10>::sort(a, cmp);
        cas(a,7,10,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};

//
// ============================================================
//  N = 12
// ============================================================
//
template <>
struct sorting_network_impl<12>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<11>::sort(a, cmp);
        cas(a,7,11,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};

//
// ============================================================
//  N = 13
// ============================================================
//
template <> struct sorting_network_impl<13>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<12>::sort(a, cmp);
        cas(a,7,12,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};

//
// ============================================================
//  N = 14
// ============================================================
//
template <>
struct sorting_network_impl<14>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<13>::sort(a, cmp);
        cas(a,7,13,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};
//
// ============================================================
//  N = 15
// ============================================================
//
template <> struct sorting_network_impl<15>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<14>::sort(a, cmp);
        cas(a,7,14,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};
//
// ============================================================
//  N = 16
// ============================================================
//
template <> struct sorting_network_impl<16>
{
    template <typename T, typename Cmp>
    static inline void sort(T *a, Cmp cmp) noexcept
    {
        sorting_network_impl<15>::sort(a, cmp);
        cas(a,7,15,cmp);
        cas(a,6,7,cmp);
        cas(a,5,6,cmp);
        cas(a,4,5,cmp);
        cas(a,3,4,cmp);
        cas(a,2,3,cmp);
        cas(a,1,2,cmp);
        cas(a,0,1,cmp);
    }
};
//
// ============================================================
//  Bitonic sort
// ============================================================
//
namespace bitonic_detail
{
template <typename T, typename Cmp>
inline void bitonic_merge(T *a, int lo, int cnt, bool asc, Cmp cmp) noexcept
{
    if (cnt <= 1) return;
    int k = cnt / 2;
    for (int i = lo; i < lo + k; i++)
    {
        bool should_swap = asc ? cmp(a[i+k], a[i]) : cmp(a[i], a[i+k]);
        if (should_swap)
        {
            T tmp = a[i];
            a[i] = a[i+k];
            a[i+k] = tmp;
        }
    }
    bitonic_merge(a, lo,   k, asc, cmp);
    bitonic_merge(a, lo+k, k, asc, cmp);
}

template <typename T, typename Cmp>
inline void bitonic_sort_impl(T *a, int lo, int cnt, bool asc, Cmp cmp) noexcept
{
    if (cnt <= 1) return;
    int k = cnt / 2;
    bitonic_sort_impl(a, lo,   k, true,  cmp);
    bitonic_sort_impl(a, lo+k, k, false, cmp);
    bitonic_merge(a, lo, cnt, asc, cmp);
}

} // namespace bitonic_detail

template <typename T, typename Cmp>
inline void bitonic_sort(T *a, int n, Cmp cmp) noexcept
{
    bitonic_detail::bitonic_sort_impl(a, 0, n, true, cmp);
}

//
// ============================================================
//  Dispatcher principal
// ============================================================
//
template <int L, int C, typename T>
inline void sort_scores(std::vector<T>& scores) noexcept
{
    const int total = L * C;
    T *data = scores.data();
    ScoreGreater<T> cmp;
    //
    // Small exact sorting networks
    //
    if constexpr (L <= 16)
    {
        switch (total)
        {
            case  2: sorting_network< 2>(data, cmp); return;
            case  3: sorting_network< 3>(data, cmp); return;
            case  4: sorting_network< 4>(data, cmp); return;
            case  5: sorting_network< 5>(data, cmp); return;
            case  6: sorting_network< 6>(data, cmp); return;
            case  7: sorting_network< 7>(data, cmp); return;
            case  8: sorting_network< 8>(data, cmp); return;
            case  9: sorting_network< 9>(data, cmp); return;
            case 10: sorting_network<10>(data, cmp); return;
            case 11: sorting_network<11>(data, cmp); return;
            case 12: sorting_network<12>(data, cmp); return;
            case 13: sorting_network<13>(data, cmp); return;
            case 14: sorting_network<14>(data, cmp); return;
            case 15: sorting_network<15>(data, cmp); return;
            case 16: sorting_network<16>(data, cmp); return;
            default: break;
        }
    }

    //
    // Bitonic sort
    //
    if constexpr (L <= 8)
    {
        if (total <= 64 && (total & (total - 1)) == 0)
        {
            bitonic_sort(data, total, cmp);
            return;
        }
    }

    //
    // General fallback
    //
    std::partial_sort( data, data + L, data + total, cmp);
}
