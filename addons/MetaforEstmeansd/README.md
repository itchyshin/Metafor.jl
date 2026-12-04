# MetaforEstmeansd

Optional add-on for the Julia package Metafor. It adds the methods `"qe"`, `"bc"` and `"mln"` to `conv_fivenum()`:
estimating a mean and an SD from a median with a range or with quartiles (McGrath et al., 2020). The code is a Julia
translation of the R package **estmeansd** 1.0.1, which is licensed GPL-3.0-or-later. For that reason it is a separate
package under **GPL-3.0-or-later**, and it is not part of Metafor, which is GPL-2.0-only. Without the add-on,
`conv_fivenum(method = "qe")` (or `"bc"`, `"mln"`) stops with a message that asks you to add it. The method `"blue"`
and all other methods of `conv_fivenum()` work without it.

## Install

From a checkout of Metafor, in Julia:

```julia
import Pkg
Pkg.develop(path = "/path/to/Metafor.jl/addons/MetaforEstmeansd")
using MetaforEstmeansd
using Metafor
conv_fivenum(min = 1.0, median = 4.0, max = 12.0, n = 30, method = "qe")
```

Load it once per session, before the call. The add-on needs Metafor in the same environment. Julia 1.10 or later.

## Licence

GPL-3.0-or-later, see [LICENSE](LICENSE) and [NOTICE](NOTICE). Using the add-on together with Metafor on your own
computer is use, not distribution. If you redistribute the add-on, redistribute it under GPL-3.0-or-later, and keep it
apart from Metafor.
