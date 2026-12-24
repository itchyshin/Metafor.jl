# SPDX-License-Identifier: GPL-3.0-or-later
#
# MetaforEstmeansd: optional add-on for Metafor. It supplies the methods "qe", "bc" and "mln" of conv_fivenum()
# (a Julia translation of the R package estmeansd 1.0.1). Load it with `using MetaforEstmeansd`.

module MetaforEstmeansd

using Metafor
const MP = Metafor

include("estmeansd.jl")

__init__() = _register()

end
