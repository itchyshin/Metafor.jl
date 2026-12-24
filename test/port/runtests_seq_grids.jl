# SPDX-License-Identifier: GPL-2.0-only
# range(...; length=) of Julia standing for seq(..., length.out =) of R. range() differs from R's seq.default in the last
# bit of some inner points: the three grids of conv.2x2 (13 of 18 centres tried), the grid of escalc(measure = "R2F")
# (53009 of 100000 points). R's density() calls seq.int(), whose C code is one fused multiply-add per point on arm64, so
# neither range() nor seq.default equals it there (210 and 343 of 512 points for range()).
# Reference: R 4.6.0 on macOS arm64, values written with sprintf("%a") (adv22/round2-julia/seq/gen.R of the evidence
# folder of 22 December 2026). The comparison is bitwise. The seq.int() reference holds on arm64 only.
using Test
using Metafor
const MSR = Metafor
biteq(a, b) = length(a) == length(b) && all(i -> a[i] === b[i], eachindex(a))

# (centre * 1000, seq(max(0, s - 0.005), min(1, s + 0.005), length = 21)) with s = centre / 1000
const R_CONV = [
(1, [0x0p+0, 0x1.3a92a30553262p-12, 0x1.3a92a30553262p-11, 0x1.d7dbf487fcb93p-11, 0x1.3a92a30553262p-10, 0x1.89374bc6a7efap-10, 0x1.d7dbf487fcb93p-10, 0x1.13404ea4a8c16p-9, 0x1.3a92a30553262p-9, 0x1.61e4f765fd8aep-9, 0x1.89374bc6a7efap-9, 0x1.b089a02752547p-9, 0x1.d7dbf487fcb93p-9, 0x1.ff2e48e8a71dfp-9, 0x1.13404ea4a8c16p-8, 0x1.26e978d4fdf3cp-8, 0x1.3a92a30553262p-8, 0x1.4e3bcd35a8588p-8, 0x1.61e4f765fd8aep-8, 0x1.758e219652bd4p-8, 0x1.89374bc6a7efap-8]),
(3, [0x0p+0, 0x1.a36e2eb1c432dp-12, 0x1.a36e2eb1c432dp-11, 0x1.3a92a30553262p-10, 0x1.a36e2eb1c432dp-10, 0x1.0624dd2f1a9fcp-9, 0x1.3a92a30553262p-9, 0x1.6f0068db8bac7p-9, 0x1.a36e2eb1c432dp-9, 0x1.d7dbf487fcb93p-9, 0x1.0624dd2f1a9fcp-8, 0x1.205bc01a36e2fp-8, 0x1.3a92a30553262p-8, 0x1.54c985f06f695p-8, 0x1.6f0068db8bac7p-8, 0x1.89374bc6a7efap-8, 0x1.a36e2eb1c432dp-8, 0x1.bda5119ce076p-8, 0x1.d7dbf487fcb93p-8, 0x1.f212d77318fc5p-8, 0x1.0624dd2f1a9fcp-7]),
(4, [0x0p+0, 0x1.d7dbf487fcb93p-12, 0x1.d7dbf487fcb93p-11, 0x1.61e4f765fd8aep-10, 0x1.d7dbf487fcb93p-10, 0x1.26e978d4fdf3cp-9, 0x1.61e4f765fd8aep-9, 0x1.9ce075f6fd221p-9, 0x1.d7dbf487fcb93p-9, 0x1.096bb98c7e283p-8, 0x1.26e978d4fdf3cp-8, 0x1.4467381d7dbf5p-8, 0x1.61e4f765fd8aep-8, 0x1.7f62b6ae7d567p-8, 0x1.9ce075f6fd221p-8, 0x1.ba5e353f7cedap-8, 0x1.d7dbf487fcb93p-8, 0x1.f559b3d07c84cp-8, 0x1.096bb98c7e283p-7, 0x1.182a9930be0dfp-7, 0x1.26e978d4fdf3cp-7]),
(5, [0x0p+0, 0x1.0624dd2f1a9fcp-11, 0x1.0624dd2f1a9fcp-10, 0x1.89374bc6a7efap-10, 0x1.0624dd2f1a9fcp-9, 0x1.47ae147ae147bp-9, 0x1.89374bc6a7efap-9, 0x1.cac083126e979p-9, 0x1.0624dd2f1a9fcp-8, 0x1.26e978d4fdf3cp-8, 0x1.47ae147ae147bp-8, 0x1.6872b020c49bap-8, 0x1.89374bc6a7efap-8, 0x1.a9fbe76c8b43ap-8, 0x1.cac083126e979p-8, 0x1.eb851eb851eb8p-8, 0x1.0624dd2f1a9fcp-7, 0x1.16872b020c49cp-7, 0x1.26e978d4fdf3cp-7, 0x1.374bc6a7ef9dbp-7, 0x1.47ae147ae147bp-7]),
(6, [0x1.0624dd2f1a9fcp-10, 0x1.89374bc6a7efap-10, 0x1.0624dd2f1a9fcp-9, 0x1.47ae147ae147ap-9, 0x1.89374bc6a7ef9p-9, 0x1.cac083126e978p-9, 0x1.0624dd2f1a9fbp-8, 0x1.26e978d4fdf3ap-8, 0x1.47ae147ae147ap-8, 0x1.6872b020c49b9p-8, 0x1.89374bc6a7ef9p-8, 0x1.a9fbe76c8b438p-8, 0x1.cac083126e977p-8, 0x1.eb851eb851eb7p-8, 0x1.0624dd2f1a9fbp-7, 0x1.16872b020c49bp-7, 0x1.26e978d4fdf3ap-7, 0x1.374bc6a7ef9dap-7, 0x1.47ae147ae147ap-7, 0x1.5810624dd2f1ap-7, 0x1.6872b020c49bap-7]),
(37, [0x1.0624dd2f1a9fcp-5, 0x1.0a3d70a3d70a4p-5, 0x1.0e5604189374cp-5, 0x1.126e978d4fdf4p-5, 0x1.16872b020c49cp-5, 0x1.1a9fbe76c8b44p-5, 0x1.1eb851eb851ebp-5, 0x1.22d0e56041893p-5, 0x1.26e978d4fdf3bp-5, 0x1.2b020c49ba5e3p-5, 0x1.2f1a9fbe76c8bp-5, 0x1.3333333333333p-5, 0x1.374bc6a7ef9dbp-5, 0x1.3b645a1cac083p-5, 0x1.3f7ced916872bp-5, 0x1.4395810624dd3p-5, 0x1.47ae147ae147ap-5, 0x1.4bc6a7ef9db22p-5, 0x1.4fdf3b645a1cap-5, 0x1.53f7ced916872p-5, 0x1.5810624dd2f1ap-5]),
(250, [0x1.f5c28f5c28f5cp-3, 0x1.f6c8b43958106p-3, 0x1.f7ced916872bp-3, 0x1.f8d4fdf3b645ap-3, 0x1.f9db22d0e5604p-3, 0x1.fae147ae147aep-3, 0x1.fbe76c8b43958p-3, 0x1.fced916872b02p-3, 0x1.fdf3b645a1cacp-3, 0x1.fef9db22d0e56p-3, 0x1p-2, 0x1.0083126e978d5p-2, 0x1.010624dd2f1aap-2, 0x1.0189374bc6a7fp-2, 0x1.020c49ba5e354p-2, 0x1.028f5c28f5c29p-2, 0x1.03126e978d4fep-2, 0x1.0395810624dd3p-2, 0x1.04189374bc6a8p-2, 0x1.049ba5e353f7dp-2, 0x1.051eb851eb852p-2]),
(333, [0x1.4fdf3b645a1cbp-2, 0x1.50624dd2f1aap-2, 0x1.50e5604189375p-2, 0x1.516872b020c4ap-2, 0x1.51eb851eb851fp-2, 0x1.526e978d4fdf4p-2, 0x1.52f1a9fbe76c9p-2, 0x1.5374bc6a7ef9ep-2, 0x1.53f7ced916873p-2, 0x1.547ae147ae148p-2, 0x1.54fdf3b645a1dp-2, 0x1.55810624dd2f2p-2, 0x1.5604189374bc7p-2, 0x1.56872b020c49cp-2, 0x1.570a3d70a3d71p-2, 0x1.578d4fdf3b646p-2, 0x1.5810624dd2f1bp-2, 0x1.589374bc6a7fp-2, 0x1.5916872b020c5p-2, 0x1.599999999999ap-2, 0x1.5a1cac083126fp-2]),
(500, [0x1.fae147ae147aep-2, 0x1.fb645a1cac083p-2, 0x1.fbe76c8b43958p-2, 0x1.fc6a7ef9db22dp-2, 0x1.fced916872b02p-2, 0x1.fd70a3d70a3d7p-2, 0x1.fdf3b645a1cacp-2, 0x1.fe76c8b439581p-2, 0x1.fef9db22d0e56p-2, 0x1.ff7ced916872bp-2, 0x1p-1, 0x1.004189374bc6ap-1, 0x1.0083126e978d5p-1, 0x1.00c49ba5e354p-1, 0x1.010624dd2f1aap-1, 0x1.0147ae147ae14p-1, 0x1.0189374bc6a7fp-1, 0x1.01cac083126eap-1, 0x1.020c49ba5e354p-1, 0x1.024dd2f1a9fbep-1, 0x1.028f5c28f5c29p-1]),
(620, [0x1.3ae147ae147aep-1, 0x1.3b22d0e560418p-1, 0x1.3b645a1cac083p-1, 0x1.3ba5e353f7ceep-1, 0x1.3be76c8b43958p-1, 0x1.3c28f5c28f5c2p-1, 0x1.3c6a7ef9db22dp-1, 0x1.3cac083126e98p-1, 0x1.3ced916872b02p-1, 0x1.3d2f1a9fbe76cp-1, 0x1.3d70a3d70a3d7p-1, 0x1.3db22d0e56042p-1, 0x1.3df3b645a1cacp-1, 0x1.3e353f7ced916p-1, 0x1.3e76c8b439581p-1, 0x1.3eb851eb851ecp-1, 0x1.3ef9db22d0e56p-1, 0x1.3f3b645a1cacp-1, 0x1.3f7ced916872bp-1, 0x1.3fbe76c8b4396p-1, 0x1.4p-1]),
(813, [0x1.9db22d0e56041p-1, 0x1.9df3b645a1cacp-1, 0x1.9e353f7ced916p-1, 0x1.9e76c8b43958p-1, 0x1.9eb851eb851ebp-1, 0x1.9ef9db22d0e56p-1, 0x1.9f3b645a1cacp-1, 0x1.9f7ced916872ap-1, 0x1.9fbe76c8b4395p-1, 0x1.ap-1, 0x1.a04189374bc6ap-1, 0x1.a083126e978d4p-1, 0x1.a0c49ba5e353fp-1, 0x1.a10624dd2f1aap-1, 0x1.a147ae147ae14p-1, 0x1.a189374bc6a7ep-1, 0x1.a1cac083126e9p-1, 0x1.a20c49ba5e354p-1, 0x1.a24dd2f1a9fbep-1, 0x1.a28f5c28f5c28p-1, 0x1.a2d0e56041893p-1]),
(871, [0x1.bb645a1cac083p-1, 0x1.bba5e353f7ceep-1, 0x1.bbe76c8b43958p-1, 0x1.bc28f5c28f5c2p-1, 0x1.bc6a7ef9db22dp-1, 0x1.bcac083126e98p-1, 0x1.bced916872b02p-1, 0x1.bd2f1a9fbe76cp-1, 0x1.bd70a3d70a3d7p-1, 0x1.bdb22d0e56042p-1, 0x1.bdf3b645a1cacp-1, 0x1.be353f7ced916p-1, 0x1.be76c8b439581p-1, 0x1.beb851eb851ecp-1, 0x1.bef9db22d0e56p-1, 0x1.bf3b645a1cacp-1, 0x1.bf7ced916872bp-1, 0x1.bfbe76c8b4396p-1, 0x1.cp-1, 0x1.c04189374bc6ap-1, 0x1.c083126e978d5p-1]),
(900, [0x1.ca3d70a3d70a4p-1, 0x1.ca7ef9db22d0ep-1, 0x1.cac083126e979p-1, 0x1.cb020c49ba5e4p-1, 0x1.cb4395810624ep-1, 0x1.cb851eb851eb8p-1, 0x1.cbc6a7ef9db23p-1, 0x1.cc083126e978ep-1, 0x1.cc49ba5e353f8p-1, 0x1.cc8b439581062p-1, 0x1.ccccccccccccdp-1, 0x1.cd0e560418938p-1, 0x1.cd4fdf3b645a2p-1, 0x1.cd916872b020cp-1, 0x1.cdd2f1a9fbe77p-1, 0x1.ce147ae147ae2p-1, 0x1.ce5604189374cp-1, 0x1.ce978d4fdf3b6p-1, 0x1.ced916872b021p-1, 0x1.cf1a9fbe76c8cp-1, 0x1.cf5c28f5c28f6p-1]),
(994, [0x1.fa5e353f7ced9p-1, 0x1.fa9fbe76c8b44p-1, 0x1.fae147ae147aep-1, 0x1.fb22d0e560418p-1, 0x1.fb645a1cac083p-1, 0x1.fba5e353f7ceep-1, 0x1.fbe76c8b43958p-1, 0x1.fc28f5c28f5c2p-1, 0x1.fc6a7ef9db22dp-1, 0x1.fcac083126e98p-1, 0x1.fced916872b02p-1, 0x1.fd2f1a9fbe76cp-1, 0x1.fd70a3d70a3d7p-1, 0x1.fdb22d0e56042p-1, 0x1.fdf3b645a1cacp-1, 0x1.fe353f7ced916p-1, 0x1.fe76c8b439581p-1, 0x1.feb851eb851ecp-1, 0x1.fef9db22d0e56p-1, 0x1.ff3b645a1cacp-1, 0x1.ff7ced916872bp-1]),
(995, [0x1.fae147ae147aep-1, 0x1.fb22d0e560418p-1, 0x1.fb645a1cac083p-1, 0x1.fba5e353f7ceep-1, 0x1.fbe76c8b43958p-1, 0x1.fc28f5c28f5c2p-1, 0x1.fc6a7ef9db22dp-1, 0x1.fcac083126e98p-1, 0x1.fced916872b02p-1, 0x1.fd2f1a9fbe76cp-1, 0x1.fd70a3d70a3d7p-1, 0x1.fdb22d0e56042p-1, 0x1.fdf3b645a1cacp-1, 0x1.fe353f7ced916p-1, 0x1.fe76c8b439581p-1, 0x1.feb851eb851ecp-1, 0x1.fef9db22d0e56p-1, 0x1.ff3b645a1cacp-1, 0x1.ff7ced916872bp-1, 0x1.ffbe76c8b4396p-1, 0x1p+0]),
(996, [0x1.fb645a1cac083p-1, 0x1.fb9f559b3d07cp-1, 0x1.fbda5119ce076p-1, 0x1.fc154c985f06fp-1, 0x1.fc504816f0069p-1, 0x1.fc8b439581062p-1, 0x1.fcc63f141205cp-1, 0x1.fd013a92a3055p-1, 0x1.fd3c36113404fp-1, 0x1.fd77318fc5048p-1, 0x1.fdb22d0e56042p-1, 0x1.fded288ce703bp-1, 0x1.fe28240b78034p-1, 0x1.fe631f8a0902ep-1, 0x1.fe9e1b089a027p-1, 0x1.fed916872b021p-1, 0x1.ff141205bc01ap-1, 0x1.ff4f0d844d014p-1, 0x1.ff8a0902de00dp-1, 0x1.ffc504816f007p-1, 0x1p+0]),
(997, [0x1.fbe76c8b43958p-1, 0x1.fc1bda5119cep-1, 0x1.fc504816f0069p-1, 0x1.fc84b5dcc63f1p-1, 0x1.fcb923a29c77ap-1, 0x1.fced916872b02p-1, 0x1.fd21ff2e48e8ap-1, 0x1.fd566cf41f213p-1, 0x1.fd8adab9f559bp-1, 0x1.fdbf487fcb924p-1, 0x1.fdf3b645a1cacp-1, 0x1.fe28240b78034p-1, 0x1.fe5c91d14e3bdp-1, 0x1.fe90ff9724745p-1, 0x1.fec56d5cfaacep-1, 0x1.fef9db22d0e56p-1, 0x1.ff2e48e8a71dep-1, 0x1.ff62b6ae7d567p-1, 0x1.ff972474538efp-1, 0x1.ffcb923a29c78p-1, 0x1p+0]),
(999, [0x1.fced916872b02p-1, 0x1.fd14e3bcd35a8p-1, 0x1.fd3c36113404fp-1, 0x1.fd63886594af5p-1, 0x1.fd8adab9f559bp-1, 0x1.fdb22d0e56042p-1, 0x1.fdd97f62b6ae8p-1, 0x1.fe00d1b71758ep-1, 0x1.fe28240b78034p-1, 0x1.fe4f765fd8adbp-1, 0x1.fe76c8b439581p-1, 0x1.fe9e1b089a027p-1, 0x1.fec56d5cfaacep-1, 0x1.feecbfb15b574p-1, 0x1.ff141205bc01ap-1, 0x1.ff3b645a1cacp-1, 0x1.ff62b6ae7d567p-1, 0x1.ff8a0902de00dp-1, 0x1.ffb15b573eab3p-1, 0x1.ffd8adab9f55ap-1, 0x1p+0]),
]

# (index, value) of seq(1e-04, 0.9999, length = 10^5)
const R_GRID = [(1, 0x1.a36e2eb1c432dp-14), (2, 0x1.cd5d8f7d9792cp-14), (3, 0x1.f74cf0496af2cp-14), (4, 0x1.109e288a9f296p-13), (5, 0x1.2595d8f088d95p-13), (7, 0x1.4f8539bc5c394p-13), (10, 0x1.8e6c4aee19494p-13), (11, 0x1.a363fb5402f94p-13), (13, 0x1.cd535c1fd6592p-13), (100, 0x1.1db009d84824fp-10), (1000, 0x1.4a9121d42f3f5p-7), (3333, 0x1.11b98b05ce78ap-5), (12345, 0x1.f9ec7c64ba7fdp-4), (50000, 0x1.fffeb084f9a17p-2), (50001, 0x1.0000a7bd832f5p-1), (77777, 0x1.8e304bf09be0bp-1), (99998, 0x1.fff045987db4bp-1), (99999, 0x1.fff1951384135p-1), (100000, 0x1.fff2e48e8a71ep-1)]

# density() of the sample below: bw, then (index, x) of the 512 points
const R_DENS_BW = 0x1.82a0b29ef7c51p-2
const R_DENS_X = [(1, -0x1.7efc42fb9ce9ep+1), (18, -0x1.5e1e13712241p+1), (35, -0x1.3d3fe3e6a7983p+1), (52, -0x1.1c61b45c2cef5p+1), (69, -0x1.f70709a3648cep+0), (86, -0x1.b54aaa8e6f3b3p+0), (103, -0x1.738e4b7979e97p+0), (120, -0x1.31d1ec648497cp+0), (137, -0x1.e02b1a9f1e8cp-1), (154, -0x1.5cb25c7533e89p-1), (171, -0x1.b2733c96928a5p-2), (188, -0x1.570380857a86ep-3), (205, 0x1.6dbef044600dcp-4), (222, 0x1.62613864ed4a5p-2), (239, 0x1.34a95a5c61489p-1), (256, 0x1.b82218864becp-1), (273, 0x1.1dcd6b581b47cp+0), (290, 0x1.5f89ca6d10997p+0), (307, 0x1.a146298205eb3p+0), (324, 0x1.e3028896fb3cep+0), (341, 0x1.125f73d5f8475p+1), (358, 0x1.333da36072f03p+1), (375, 0x1.541bd2eaed99p+1), (392, 0x1.74fa02756841ep+1), (409, 0x1.95d831ffe2eacp+1), (426, 0x1.b6b6618a5d939p+1), (443, 0x1.d7949114d83c7p+1), (460, 0x1.f872c09f52e55p+1), (477, 0x1.0ca87814e6c71p+2), (494, 0x1.1d178fda241b8p+2), (511, 0x1.2d86a79f616ffp+2), (511, 0x1.2d86a79f616ffp+2), (512, 0x1.2e7e217dce74fp+2)]
const R_DENS_XORDS = [(1, -0x1.20264e258c663p+2), (18, -0x1.0948d4381758ep+2), (35, -0x1.e4d6b49544972p+1), (52, -0x1.b71bc0ba5a7c8p+1), (69, -0x1.8960ccdf7061ep+1), (86, -0x1.5ba5d90486474p+1), (103, -0x1.2deae5299c2cap+1), (120, -0x1.002ff14eb212p+1), (137, -0x1.a4e9fae78feedp+0), (154, -0x1.49741331bbb99p+0), (171, -0x1.dbfc56f7cf08ap-1), (188, -0x1.2510878c269e2p-1), (205, -0x1.b892e081f8ce8p-3), (222, 0x1.231c5d2ca8db8p-3), (239, 0x1.ff65cd6da542cp-2), (256, 0x1.b69eb6227b0bep-1), (273, 0x1.36c542c711bb3p+0), (290, 0x1.923b2a7ce5f07p+0), (307, 0x1.edb11232ba25bp+0), (324, 0x1.24937cf4472d7p+1), (341, 0x1.524e70cf31481p+1), (358, 0x1.800964aa1b62bp+1), (375, 0x1.adc45885057d5p+1), (392, 0x1.db7f4c5fef97fp+1), (409, 0x1.049d201d6cd95p+2), (426, 0x1.1b7a9a0ae1e6ap+2), (443, 0x1.325813f856f3ep+2), (460, 0x1.49358de5cc013p+2), (477, 0x1.601307d3410e8p+2), (494, 0x1.76f081c0b61bdp+2), (511, 0x1.8dcdfbae2b292p+2), (511, 0x1.8dcdfbae2b292p+2), (512, 0x1.8f264e258c663p+2)]
const R_DENS_Y = [(1, 0x1.34da1ee413b0bp-11), (18, 0x1.d673bbdda264p-9), (35, 0x1.c3e8fc4f694dp-7), (52, 0x1.11bca815d96eep-5), (69, 0x1.a679bc4610f0ep-5), (86, 0x1.b71e83a3894dp-5), (103, 0x1.90fb427ec3519p-5), (120, 0x1.0587b3a2f81aap-4), (137, 0x1.aec46147cbd57p-4), (154, 0x1.50d111216dab3p-3), (171, 0x1.ffa8062b4b79bp-3), (188, 0x1.7327b0150aa71p-2), (205, 0x1.cd319eda0139ep-2), (222, 0x1.d5245426226d7p-2), (239, 0x1.9ab6f73b64ad8p-2), (256, 0x1.545810ba14f9ep-2), (273, 0x1.195c1e7811b35p-2), (290, 0x1.bbaec290d3072p-3), (307, 0x1.3989941cee3dap-3), (324, 0x1.a54238da860e4p-4), (341, 0x1.2e063ab018009p-4), (358, 0x1.9a5a9e4fb7de9p-5), (375, 0x1.c294ffeb9c652p-6), (392, 0x1.347a8356cbb83p-6), (409, 0x1.eb5c713e03112p-6), (426, 0x1.8a907b02f486cp-5), (443, 0x1.a4723fd974bffp-5), (460, 0x1.1b82df4c5d434p-5), (477, 0x1.e1b5a92af8d08p-7), (494, 0x1.01fea74883b88p-8), (511, 0x1.5c71fb5facc76p-11), (511, 0x1.5c71fb5facc76p-11), (512, 0x1.34d94336ae708p-11)]

@testset "conv.2x2 grids equal seq() of R" begin
    for (c, r) in R_CONV
        s = c / 1000
        @test biteq(MSR._plot_seq(max(0, s - 0.005), min(1, s + 0.005), 21), r)
    end
    # the fault: range() is not seq() (centre 0.006: 17 of 21 points)
    @test !biteq(collect(range(max(0, 0.006 - 0.005), min(1, 0.006 + 0.005); length=21)), R_CONV[findfirst(x -> x[1] == 6, R_CONV)][2])
end

@testset "escalc R2F grid equals seq() of R" begin
    g = MSR._plot_seq(0.0001, 0.9999, 10^5)
    @test length(g) == 10^5
    for (i, v) in R_GRID
        @test g[i] === v
    end
    gr = collect(range(0.0001, 0.9999, length=10^5))
    @test count(((i, v),) -> gr[i] !== v, R_GRID) > 0
end

@testset "source: the three sites call the helpers" begin
    src(f) = read(joinpath(dirname(pathof(Metafor)), "port", f), String)
    @test !occursin("range(", replace(src("conv.jl"), r"#[^\n]*" => ""))
    @test occursin("R2s = _plot_seq(0.0001, 0.9999, 10^5)", src("escalc.jl"))
    @test occursin("xords = _plot_seq_int(lo_, up, n)", src("forest_trace.jl")) && occursin("xo = _plot_seq_int(from, to, n)", src("forest_trace.jl"))
end

@testset "density grids equal seq.int() of R" begin
    x = [-37, 12, 5, 88, -3, 41, 17, 230, -119, 64, 9, 73, 28, -55, 140, 33, 2, 96, -14, 51] ./ 64
    bw = R_DENS_BW; from = minimum(x) - 3bw; to = maximum(x) + 3bw; lo = from - 4bw; up = to + 4bw
    # seq.int with two points or equal ends, on every platform
    @test MSR._plot_seq_int(1.0, 2.0, 2) == [1.0, 2.0] && MSR._plot_seq_int(1.0, 2.0, 1) == [1.0] && MSR._plot_seq_int(3.0, 3.0, 4) == fill(3.0, 4)
    @test MSR._plot_seq_int(0.0, 1.0, 5) == [0.0, 0.25, 0.5, 0.75, 1.0]
    d = MSR._plot_density(x)
    d2 = MSR.r_density(x)      # density.default() by FFT (plot_r_helpers.jl)
    @test length(d.x) == 512 && d.x[1] === from && d.x[end] === to
    if Sys.ARCH === :aarch64
        xo = MSR._plot_seq_int(lo, up, 512); xs = MSR._plot_seq_int(from, to, 512)
        @test all(((i, v),) -> xo[i] === v, R_DENS_XORDS)
        @test all(((i, v),) -> xs[i] === v, R_DENS_X)
        @test all(((i, v),) -> d.x[i] === v, R_DENS_X)
        @test all(((i, v),) -> d2.x[i] === v, R_DENS_X)
        # seq.default is not seq.int here
        @test count(((i, v),) -> MSR._plot_seq(from, to, 512)[i] !== v, R_DENS_X) > 0
    end
    # the density itself is a direct circular sum, not R's FFT: equal to rounding only
    ymax = maximum(v for (_, v) in R_DENS_Y)
    @test all(((i, v),) -> abs(d.y[i] - v) <= 1e-13 * ymax, R_DENS_Y)
    @test all(((i, v),) -> abs(d2.y[i] - v) <= 1e-13 * ymax, R_DENS_Y)
end
