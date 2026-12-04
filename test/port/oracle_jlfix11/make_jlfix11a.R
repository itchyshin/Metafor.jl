# Oracle for test/port/runtests_jlfix11.jl, part A: R's sort() of character values (ICU collation) and the order of
# factor levels in a meta-regression. Run in a UTF-8 locale with ICU (R's default on macOS):
#   LC_ALL=en_AU.UTF-8 R_LIBS=<Rlib-5.3-4> Rscript make_jlfix11a.R
suppressPackageStartupMessages({library(metafor); library(jsonlite)})
stopifnot(capabilities("ICU"))
out <- list(version=as.character(packageVersion("metafor")), collate=Sys.getlocale("LC_COLLATE"), icu=capabilities("ICU"),
            icu_version=unname(extSoftVersion()["ICU"]))
# 1. hand-picked strings: accents on every vowel and many consonants, ligatures, letters with stroke, special letters
hand <- c("e","é","è","ê","ë","ē","ĕ","ė","ę","ě","E","É","È","Ê","Ë","a","á","à","â","ä","ã","å","ā","ă","ą","ǎ","A","Å","Ä",
  "o","ó","ò","ô","ö","õ","ő","ø","ǿ","O","Ø","Ö","Ő","oe","œ","Œ","OE","œuvre","oeuvre","Oeuvre","ae","æ","Æ","AE","ǽ","af",
  "ss","ß","ẞ","SS","Ss","st","s","ſ","š","ś","ş","ș","Š","Straße","Strasse","Strase","d","đ","Đ","ð","Ð","ď","dz","ǆ","ǅ",
  "l","ł","Ł","ľ","ĺ","ŀ","lj","ǉ","h","ħ","Ħ","i","ı","İ","í","ï","ij","ĳ","Ĳ","n","ñ","ń","ň","ŋ","Ŋ","ŉ","'n",
  "t","ţ","ť","ŧ","th","þ","Þ","z","ž","ź","ż","Ž","k","ĸ","q","r","ř","u","ú","ù","û","ü","ű","ů","ų","y","ý","ÿ","Ÿ","c","ç","č","ć",
  "g","ğ","ģ","ǧ","Øst","Ost","oz","Ore","Øre","Ærø","Åland","Aaland","Zürich","Zurich","Zwolle","Łódź","Lodz","Kraków","Krakow",
  "São Paulo","Sao Paulo","naïve","naive","café","cafe","Café","résumé","resume","Résumé","ª","º","²","2","³","¹","½","1/2","µ","mu",
  "α","β","Ω","ω","я","Я","а","б","ж","€","$","£","¥","§","©","®","°","±","×","÷","¡","¿","«","»","-","–","—","_"," ","x y","x-y","x_y",
  "ǀ","ʼ","ﬁ","fi","ﬀ","ff","Ǆ","ǈ","ǋ","Ǳ","ǳ","ȷ","ɐ","ə","ɛ","ʃ","ʒ","Ŕ","ŕ","Ŭ","ŭ","ẞa","ßa","ssa","ẽ","ỳ","ạ","ḍ","ṇ","ṣ","ṭ","ẓ")
hand <- unique(hand)
out$hand <- hand
out$hand_sorted <- sort(hand)
out$hand_factor_levels <- levels(factor(hand))
# 2. random strings from a pool of Latin letters (with accents and special letters), digits, punctuation and case
set.seed(20261201)
pool <- strsplit("aAáÁàâäãåæÆbBcCçčdDđĐðeEéÉèêëěfgGhHħiIíìîïıjkKlLłŁmnNñŋoOóòôöõőøØœŒpqrRřsSßẞšśtTþÞuUúùûüůvwxyYýÿzZžźż0129 -_.,'&", "")[[1]]
rnd <- lapply(1:6, function(r) unique(replicate(400, paste(sample(pool, sample(1:5, 1), replace=TRUE), collapse=""))))
out$random <- rnd
out$random_sorted <- lapply(rnd, sort)
# 3. meta-regressions on a character moderator whose levels need the collation
dat <- escalc(measure="RR", ai=tpos, bi=tneg, ci=cpos, di=cneg, data=dat.bcg)
fits <- list(
  ost = c("Øst","oz","Øst","oz","Ost","Øst","oz","Ost","Øst","oz","Ost","Øst","oz"),
  ess = c("Straße","Strasse","Strase","Straße","Strasse","Strase","Straße","Strasse","Strase","Straße","Strasse","Strase","Straße"),
  acc = c("è","é","e","ê","è","é","e","ê","è","é","e","ê","è"),
  lig = c("œuvre","oeuvre","Oeuvre","œuvre","oeuvre","Oeuvre","œuvre","oeuvre","Oeuvre","œuvre","oeuvre","Oeuvre","œuvre"),
  stroke = c("Łódź","Lodz","Lódz","Łódź","Lodz","Lódz","Łódź","Lodz","Lódz","Łódź","Lodz","Lódz","Łódź"),
  nord = c("Ærø","Aero","Århus","Aarhus","Ærø","Aero","Århus","Aarhus","Ærø","Aero","Århus","Aarhus","Ærø"))
out$data <- list(yi=as.numeric(dat$yi), vi=as.numeric(dat$vi))
out$fits <- lapply(fits, function(g) {
  d <- dat; d$grp <- g
  m <- rma(yi, vi, mods=~grp, data=d)
  list(grp=g, levels=levels(factor(g)), names=rownames(m$beta), coef=as.numeric(m$beta), se=as.numeric(m$se),
       text=capture.output(print(m)))
})
writeLines(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=FALSE), "oracle-jlfix11a.json")
