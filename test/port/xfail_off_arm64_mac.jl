# SPDX-License-Identifier: GPL-2.0-only
# Strict expected failures off macOS arm64 (22 December 2026).
#
# Parity with R is defined on macOS arm64 with every METAFOR_* switch unset. Some tests compare with numbers that R gives
# on that platform only (R's own results differ on x86-64 Linux by more than the test's tolerance), or that the port
# reaches only through R's order of arithmetic, a path that exists on macOS arm64 only (COMPATIBILITY.md). The owner
# ruled on 21 December 2026: accept strict expected failures with reasons. No tolerance, reference or oracle is changed:
#
#   * on macOS arm64 every such test runs as before (`@test`), and a failure is red;
#   * elsewhere a listed test is a recorded broken test (`@test_broken`). Julia reports an error ("Unexpected Pass")
#     when a listed test starts to pass, so the lists cannot go stale silently;
#   * a test that is not listed stays `@test` everywhere.
#
# The lists and their reasons are in test/port/XFAIL-OFF-ARM64-MAC-22dec.md. They were measured on x86-64 Linux
# (Totoro, glibc 2.39) with Julia 1.13.4 and Julia 1.10.14; where the two differ the list depends on `VERSION`.
# Not measured: Linux arm64, Windows, Intel Mac, Julia 1.11 and 1.12 (treated as 1.13).
using Test

const XF_ARM64_MAC = Sys.isapple() && Sys.ARCH === :aarch64
const XF_JULIA_110 = VERSION < v"1.11"

# The list for this Julia version: `new` for Julia 1.11 or later, `old` for Julia 1.10.
xf_list(new, old=new) = Set(XF_JULIA_110 ? old : new)

"""
    xf_test(known, key, ok)

`@test ok` on macOS arm64 and for a `key` that is not in `known`; `@test_broken ok` for a listed key elsewhere.
Call it inside a `@testset`. A failure of an unlisted key prints the key.
"""
function xf_test(known, key, ok::Bool)
    if !XF_ARM64_MAC && key in known
        @test_broken ok
    else
        ok || println("XF-UNLISTED ", repr(key))
        @test ok
    end
    return ok
end

"""
    xf_split(known, failed)

For a suite that counts failing case ids: off macOS arm64 every id in `known` becomes one recorded broken test (red when it
no longer fails), and the ids that are not listed are returned; on macOS arm64 `failed` is returned unchanged.
"""
function xf_split(known, failed)
    XF_ARM64_MAC && return collect(failed)
    for id in sort(collect(known))
        @test_broken !(id in failed)
    end
    return [id for id in failed if !(id in known)]
end
