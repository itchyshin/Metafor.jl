20 Dec 2026, lane jl-n-glmm. Evidence only; NOT wired, no label depends on it, no ruling is applied.
The two CM.EL cases GL_niel_cmel and GL_tzero_cmel (records Rma_fresh, SummaryGlmm_fresh) against R under six Hessian settings
(default numDeriv r = 16; hessianCtrl r = 4, 6, 8; hesspack pracma; hesspack calculus). Port values: the record's own results file.
tzero: every element but the Wald heterogeneity statistic is within kind B of R's r = 4, 6, 8, pracma and calculus results.
       QE.Wld: R's own settings do not agree (0.1176 default, 0.1632 r4, 0.118636 r6 and r8, 0.118582 pracma, 0.119038 calculus); the port
       gives 0.118636 (r6 within kind B, r8 1.4e-6).
niel:  R's r = 6, r = 8, pracma and calculus agree with each other to 5e-8 relative (se 0.35104086 to 0.35104088); the port's se is
       0.35104050, 1.07e-6 relative away, just outside kind B (1e-6). se, zval, vb, QM, ci.ub and the tau2 limits miss by 1.0e-6 to 2.2e-6.
       So the port's accurate Hessian (Richardson r = 4 on the tightly integrated objective) does not reach R's pracma / calculus
       values within the record tolerance on this fit.
