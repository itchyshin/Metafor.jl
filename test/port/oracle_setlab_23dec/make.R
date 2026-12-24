# metafor 5.3-4: .setlab() for every measure it names; writes JSON, stored here as a tab-separated table
suppressMessages(library(metafor)); library(jsonlite); f<-getFromNamespace(".setlab","metafor")
src<-paste(deparse(f),collapse=" "); m<-unique(regmatches(src,gregexpr('"[A-Z][A-Z0-9]+"',src))[[1]]); m<-gsub('"','',m); m<-setdiff(m,"FALSE"); m<-c(m,"GEN")
fs<-list(none="FALSE",exp=deparse(exp),transf_exp_int=deparse(transf.exp.int),transf_ztor=deparse(transf.ztor),transf_ztor_int=deparse(transf.ztor.int),tanh=deparse(tanh),transf_ztor2=deparse(transf.ztor2),
 transf_ilogit=deparse(transf.ilogit),transf_ilogit_int=deparse(transf.ilogit.int),transf_iprobit=deparse(transf.iprobit),transf_iprobit_int=deparse(transf.iprobit.int),transf_iarcsin=deparse(transf.iarcsin),transf_iarcsin_int=deparse(transf.iarcsin.int),
 transf_ipft_hm=deparse(transf.ipft.hm),transf_isqrt=deparse(transf.isqrt),transf_iahw=deparse(transf.iahw),transf_iahw_int=deparse(transf.iahw.int),transf_iabt=deparse(transf.iabt),transf_iabt_int=deparse(transf.iabt.int),sqrt=deparse(sqrt))
o<-list(); for(x in m) for(n in names(fs)) for(w in c("transf","atransf")) for(s in c(TRUE,FALSE)) { if(n=="none"&&w=="atransf") next
 v<-f(x, if(w=="transf") fs[[n]] else "FALSE", if(w=="atransf") fs[[n]] else "FALSE", if(s) 3 else 1, short=s); o[[length(o)+1]]<-list(measure=x,fun=n,way=w,short=s,label=if(is.expression(v)) paste0("EXPR:",as.character(v)) else v) }
cat(toJSON(o,auto_unbox=TRUE),file=commandArgs(TRUE)[1]); cat(length(m),length(o),"\n")
