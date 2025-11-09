/**
 * @file config.h
 * @brief Configuration and platform-specific definitions for StatsCore
 */

#ifndef STATSCORE_CONFIG_H
#define STATSCORE_CONFIG_H

/* Version information */
#define STATSCORE_VERSION_MAJOR 1
#define STATSCORE_VERSION_MINOR 0
#define STATSCORE_VERSION_PATCH 0

/* Platform detection */
#if defined(_WIN32) || defined(_WIN64)
    #define STATSCORE_PLATFORM_WINDOWS
#elif defined(__linux__)
    #define STATSCORE_PLATFORM_LINUX
#elif defined(__APPLE__) && defined(__MACH__)
    #define STATSCORE_PLATFORM_MACOS
#else
    #define STATSCORE_PLATFORM_UNIX
#endif

/* Compiler detection */
#if defined(__GNUC__) || defined(__GNUG__)
    #define STATSCORE_COMPILER_GCC
#elif defined(__clang__)
    #define STATSCORE_COMPILER_CLANG
#elif defined(_MSC_VER)
    #define STATSCORE_COMPILER_MSVC
#endif

/* API export/import macros */
#ifdef STATSCORE_PLATFORM_WINDOWS
    #ifdef STATSCORE_BUILD_SHARED
        #define STATSCORE_API __declspec(dllexport)
    #else
        #define STATSCORE_API __declspec(dllimport)
    #endif
#else
    #define STATSCORE_API __attribute__((visibility("default")))
#endif

/* Inline hints */
#ifdef STATSCORE_COMPILER_MSVC
    #define STATSCORE_INLINE __forceinline
#else
    #define STATSCORE_INLINE static inline __attribute__((always_inline))
#endif

/* Restrict keyword */
#ifdef STATSCORE_COMPILER_MSVC
    #define STATSCORE_RESTRICT __restrict
#else
    #define STATSCORE_RESTRICT restrict
#endif

/* Pure function attribute (no side effects) */
#ifdef STATSCORE_COMPILER_MSVC
    #define STATSCORE_PURE
#else
    #define STATSCORE_PURE __attribute__((pure))
#endif

/* Const function attribute (depends only on parameters) */
#ifdef STATSCORE_COMPILER_MSVC
    #define STATSCORE_CONST
#else
    #define STATSCORE_CONST __attribute__((const))
#endif

/* Thread-local storage */
#ifdef STATSCORE_COMPILER_MSVC
    #define STATSCORE_THREAD_LOCAL __declspec(thread)
#else
    #define STATSCORE_THREAD_LOCAL __thread
#endif

/* Precision constants */
#define STATSCORE_FLOAT_EPSILON 1.19209290e-7f
#define STATSCORE_DOUBLE_EPSILON 2.2204460492503131e-16

/* Maximum iterations for iterative methods */
#define STATSCORE_MAX_ITERATIONS 100

/* Header-only mode */
#ifdef STATSCORE_HEADER_ONLY
    #undef STATSCORE_API
    #define STATSCORE_API static inline
#endif

#endif /* STATSCORE_CONFIG_H */
