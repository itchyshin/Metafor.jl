include(ARGS[1]); using .Metafor, Logging; const MP = Metafor
bcg = (tpos=[4,6,3,62,33,180,8,505,29,17,186,5,27], tneg=[119,300,228,13536,5036,1361,2537,87886,7470,1699,50448,2493,16886], cpos=[11,29,11,248,47,372,10,499,45,65,141,3,29], cneg=[128,274,209,12619,5761,1079,619,87892,7232,1600,27197,2338,17825])
es = MP.escalc("RR"; ai=bcg.tpos, bi=bcg.tneg, ci=bcg.cpos, di=bcg.cneg)
with_logger(NullLogger()) do
    ci = MP.confint(MP.selmodel(MP.rma_uni(es.yi, es.vi; method="ML"); type="beta"); delta=1); println("17-digit inputs: ", ci.random)
end
