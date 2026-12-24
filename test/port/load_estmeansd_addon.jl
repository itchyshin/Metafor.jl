# SPDX-License-Identifier: GPL-2.0-only
# Loads the optional add-on MetaforEstmeansd into the Metafor module that a test file has included
# (include(.../src/Metafor.jl) gives Main.Metafor, which is not a package, so `using MetaforEstmeansd` cannot be used).
# The add-on's own code is included unchanged; only the module wrapper differs from addons/MetaforEstmeansd/src.
# Usage in a test file, after `using .Metafor`:  include(joinpath(@__DIR__, "load_estmeansd_addon.jl"))
module MetaforEstmeansd
const MP = Main.Metafor
include(joinpath(@__DIR__, "..", "..", "addons", "MetaforEstmeansd", "src", "estmeansd.jl"))
_register()
end
