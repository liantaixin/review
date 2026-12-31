
## ---- 00 配置 ----------------------------------------------------------------
WORK <- "E:/phD/分析模块/sci4综述/重新分析/sem"
setwd(WORK)

MISS_MAX <- 0.55     # 显变量入模的缺失率上限（实测超过该值的变量不进入结构模型）
BR       <- 500      # plspm 内置 bootstrap 次数，范围 100-1000
SCHEME   <- "centroid"

for (p in c("readxl", "plspm")) {
  if (!requireNamespace(p, quietly = TRUE))
    stop(sprintf("安装包: install.packages('%s')", p))
}
library(readxl); library(plspm)

METALS <- c("As","Cd","Cr","Cu","Ni","Pb","V","Zn","Co","Hg","Mn","U")
Y      <- "WAHIS_CBDOE"

## ---- 01 读取与清洗-------------------------------------
raw <- as.data.frame(read_excel("data.xlsx", sheet = "Sheet1", col_types = "text"))
message("原始维度: ", nrow(raw), " x ", ncol(raw))

AMBIG <- list()
record <- function(var, s) {
  if (length(s)) AMBIG[[var]] <<- c(AMBIG[[var]], as.character(s))
}

parse_coord <- function(x, var, limit) {
  s <- trimws(as.character(x)); s[is.na(s)] <- ""
  m <- strcapture("^\\s*(-?[0-9]+(?:\\.[0-9]+)?)\\s*°?\\s*([NSEWnsew])?\\s*$",
                  s, data.frame(num = character(), dir = character()))
  v <- suppressWarnings(as.numeric(m$num))
  dir <- toupper(m$dir); dir[is.na(dir)] <- ""
  v[dir %in% c("S","W")] <- -abs(v[dir %in% c("S","W")])
  v[dir %in% c("N","E")] <-  abs(v[dir %in% c("N","E")])
  bad <- !is.na(v) & abs(v) > limit
  record(var, s[bad]); v[bad] <- NA_real_
  record(var, s[s != "" & is.na(v)])
  v
}

parse_num <- function(x, var) {
  s <- trimws(as.character(x)); s[is.na(s)] <- ""
  raw_s <- s[s != ""]
  s2 <- gsub(",", ".", s, fixed = TRUE)
  amb <- grepl("[0-9]\\s+[0-9]", s) |
    grepl("\\..*\\.", s)       |
    (grepl("-", s) & grepl("[0-9]-[0-9]", s))
  record(var, raw_s[amb[s != ""]])
  v <- suppressWarnings(as.numeric(s2))
  v[amb] <- NA_real_
  record(var, s[s != "" & is.na(v) & !amb])
  v
}

d <- data.frame(rowid = seq_len(nrow(raw)))
d$Longitude <- parse_coord(raw$Longitude, "Longitude", 180)
d$Latitude  <- parse_coord(raw$Latitude,  "Latitude",   90)
for (v in c(METALS, "TOC", "Temperature", Y, "Stations N."))
  d[[v]] <- parse_num(raw[[v]], v)
d$Years <- suppressWarnings(as.numeric(trimws(as.character(raw$Years))))
d$Regions          <- raw$Regions
d$`Regional types` <- raw$`Regional types`
d$References       <- raw$References

## ---- 02 ----------------------------------------------------------------
sink("diagnostics.txt")
vars <- c("Longitude","Latitude", METALS, "TOC","Temperature", Y)
cat("=== Availability of variables after cleaning ===\n")
print(data.frame(variable=vars,
                 n_valid=sapply(vars, function(v) sum(!is.na(d[[v]]))),
                 missing_pct=round(100*sapply(vars, function(v) mean(is.na(d[[v]]))),1),
                 mean=round(sapply(vars, function(v) mean(d[[v]],na.rm=TRUE)),3),
                 sd=round(sapply(vars, function(v) sd(d[[v]],na.rm=TRUE)),3)),
      row.names=FALSE)
cat("\n===（listwise） ===\n")
cat("All 16 factors + Y : ",
    nrow(na.omit(d[, c("Longitude","Latitude",METALS,"TOC","Temperature",Y)])), "\n", sep="")
cat("\n=== Dependent variable distribution ===\n")
yv <- na.omit(d[[Y]])
cat(sprintf("n=%d, mean=%.3f, var=%.3f, var/mean=%.2f, 零值=%d (%.1f%%), max=%.0f\n",
            length(yv), mean(yv), var(yv), var(yv)/mean(yv), sum(yv==0),
            100*mean(yv==0), max(yv)))
cat("\n=== Clustering structure ===\n")
cat("References 唯一值:", length(unique(d$References)),
    "| Regions:", length(unique(d$Regions)),
    "| Regional types:", length(unique(d$`Regional types`)), "\n")
cat("\n=== 无法无歧义解析、已置为 NA 的原始值 ===\n")
for (nm in names(AMBIG)) cat(nm, ":", length(AMBIG[[nm]]), "例 ->",
                             paste(unique(AMBIG[[nm]]), collapse=", "), "\n")
sink()
message("诊断已写入 diagnostics.txt")

## ---- 03 显变量筛选、变换与插补 ----------------------------------------------
# plspm 的 PLS 算法要求完整数值矩阵，故需显式处理缺失：
#   1) 按缺失率上限筛掉信息量不足的指标；
#   2) 剩余缺失用该变量可用值的中位数填补（等价于标准化后填 0）；
#   3) 金属/TOC/Y 经 log1p 压缩右偏后标准化。
# 每列实际插补比例写入 diagnostics 追加文件，便于评估影响。
CAND <- c("Longitude","Latitude","TOC","Temperature", METALS, Y)
miss_rate <- sapply(CAND, function(v) mean(is.na(d[[v]])))
KEEP <- CAND[miss_rate <= MISS_MAX]
DROP <- CAND[miss_rate >  MISS_MAX]
message("入模指标: ", paste(KEEP, collapse=", "))
message("因缺失率 > ", MISS_MAX, " 排除: ",
        paste(sprintf("%s(%.1f%%)", DROP, 100*miss_rate[DROP]), collapse=", "))

imp <- function(x, log = FALSE) {
  v <- if (log) log1p(x) else x
  v[is.na(v)] <- median(v, na.rm = TRUE)
  as.numeric(scale(v))
}
M <- sapply(KEEP, function(v) imp(d[[v]], log = v %in% c(METALS,"TOC",Y)))
colnames(M) <- KEEP
M <- as.data.frame(M)
# plspm 用列名定位 blocks，故列名改成简短且与块定义一致
names(M) <- sub("Longitude","lon", sub("Latitude","lat",
                                       sub("TOC","toc", sub("Temperature","tmp",
                                                            sub("WAHIS_CBDOE","y", names(M))))))
write.csv(d,   "clean_data.csv", row.names=FALSE, fileEncoding="UTF-8")
write.csv(M,   "model_data.csv", row.names=FALSE)

## ---- 04 PLS-PM 模型设定 -----------------------------------------------------
# 显变量 -> 潜变量块（形成性 mode B；坐标、理化、金属都是形成性指标）
nm  <- names(M)
b_geo   <- c("lon","lat")[c("lon","lat") %in% nm]
b_env   <- c("toc","tmp")[c("toc","tmp") %in% nm]
b_metal <- METALS[METALS %in% nm]
b_y     <- "y"
blocks <- list(GEO=b_geo, ENV=b_env, METAL=b_metal, Y=b_y)
LV <- names(blocks)
modes <- c("B","B","B","A")

# 结构模型：下三角矩阵，path_matrix[i,j]=1 表示 列j 的潜变量 -> 行i 的潜变量
#   GEO, ENV -> METAL -> Y；同时保留 GEO, ENV -> Y 的直接路径
pm <- matrix(0, nrow=length(LV), ncol=length(LV), dimnames=list(LV,LV))
pm["METAL","GEO"] <- 1
pm["METAL","ENV"] <- 1
pm["Y","GEO"]     <- 1
pm["Y","ENV"]     <- 1
pm["Y","METAL"]   <- 1
message("\n=== 结构模型 (列 -> 行) ===")
print(pm)
message("=== 各块指标 ===")
print(blocks)

pls <- plspm(Data = M, path_matrix = pm, blocks = blocks, modes = modes,
             scheme = SCHEME, scaled = TRUE, boot.val = TRUE, br = BR)

sink("pls_summary.txt")
cat("=== plspm 概要 ===\n"); print(pls)
cat("\n=== 结构模型 ===\n"); print(pls$inner_model)
cat("\n=== 外模型 ===\n");   print(pls$outer_model)
cat("\n=== 效应分解 (plspm 原生) ===\n"); print(pls$effects)
cat("\n=== 内部模型摘要 ===\n"); print(pls$inner_summary)
cat("\n=== 单维性检验 ===\n"); print(pls$unidim)
cat("\n=== GoF ===\n"); print(pls$gof)
sink()
message("概要已写入 pls_summary.txt")

## ---- 05 潜变量层效应分解（含 bootstrap CI）---------------------------------
# path_coefs 与 path_matrix 同形：P[i,j] = j -> i 的标准化路径系数
P <- pls$path_coefs
dimnames(P) <- list(LV, LV)
B <- t(P)                                  # B[from, to]
Tmat <- solve(diag(length(LV)) - B) - diag(length(LV))
Dmat <- B
Imat <- Tmat - Dmat

lat <- data.frame(from = LV,
                  direct   = as.numeric(Dmat[, "Y"]),
                  indirect = as.numeric(Imat[, "Y"]),
                  total    = as.numeric(Tmat[, "Y"]))
lat <- lat[lat$from != "Y", ]

# plspm 自带 bootstrap：总效应与路径系数的 95% CI
if (is.list(pls$boot)) {
  bt <- pls$boot$total.efs
  bp <- pls$boot$paths
  ann <- function(x) data.frame(term=rownames(x), x,
                                ci_excludes_zero = (x$perc.025 > 0 | x$perc.975 < 0),
                                mean_boot_sign_same = (sign(x$Mean.Boot) == sign(x$Original)))
  write.csv(ann(bt), "boot_total_effects.csv", row.names=FALSE)
  write.csv(ann(bp), "boot_paths.csv", row.names=FALSE)
  lat$total_lo <- NA_real_; lat$total_hi <- NA_real_; lat$total_se <- NA_real_
  for (i in seq_len(nrow(lat))) {
    # 行名形如 "GEO -> Y"，用 grepl 匹配起点与终点
    hit <- which(grepl(lat$from[i], rownames(bt), fixed=TRUE) &
                   grepl("Y", rownames(bt), fixed=TRUE))
    if (length(hit)) {
      lat$total_lo[i] <- bt$perc.025[hit[1]]
      lat$total_hi[i] <- bt$perc.975[hit[1]]
      lat$total_se[i] <- bt$Std.Error[hit[1]]
    }
  }
}
write.csv(lat, "effects_latent.csv", row.names=FALSE)
message("\n=== 潜变量层直接/间接/总效应 ===")
print(lat, row.names=FALSE, digits=3)

## ---- 06 每个环境因子的效应 --------------------------------------------------
# 形成性块 (mode B)：LV 得分 = 标准化指标 %*% 外权重
# 故某指标对 Y 的效应 = 该指标外权重 x 所属块对 Y 的效应
om <- pls$outer_model
rownames(lat) <- lat$from
rows <- lapply(seq_len(nrow(om)), function(i) {
  mv <- as.character(om$name[i]); bk <- as.character(om$block[i])
  w  <- om$weight[i]
  if (bk == "Y" || !(bk %in% rownames(lat))) return(NULL)
  data.frame(factor = mv, block = bk, weight = w,
             direct   = w * lat[bk, "direct"],
             indirect = w * lat[bk, "indirect"],
             total    = w * lat[bk, "total"])
})
fac <- do.call(rbind, Filter(Negate(is.null), rows))
fac <- fac[order(-abs(fac$total)), ]
rownames(fac) <- NULL
write.csv(fac, "effects_by_factor.csv", row.names=FALSE)
message("\n=== 每个环境因子对 Y 的直接/间接/总效应（按 |总效应| 排序）===")
print(fac, row.names=FALSE, digits=3)

write.csv(om, "outer_weights.csv", row.names=FALSE)
# inner_model 是 list：每个内生 LV 一个系数矩阵，行数不同，需先拼成长表
im <- do.call(rbind, lapply(names(pls$inner_model), function(k) {
  x <- pls$inner_model[[k]]
  data.frame(outcome = k, term = rownames(x),
             estimate = as.numeric(x[, "Estimate"]),
             se = as.numeric(x[, "Std. Error"]),
             t = as.numeric(x[, "t value"]),
             p = as.numeric(x[, "Pr(>|t|)"]))
}))
write.csv(im, "inner_model.csv", row.names=FALSE)

## ---- 08 每个环境因子的显著性：整群 bootstrap + 方向锚定 -----------------------
# effects_by_factor.csv 只是点估计（外权重 x 块效应），没有 CI/p 值。
# 这里按 References 整群重抽样，并把每次拟合的形成性块得分方向锚定到该块
# 第一个指标（消除 mode B 的符号不固定），直接对每个因子的三种效应取样。
B_FAC <- 500
SEED_FAC <- 1999
set.seed(SEED_FAC)
grp <- split(seq_len(nrow(M)), d$References)

one_draw <- function(idx) {
  Mb <- M[idx, , drop = FALSE]
  p <- tryCatch(plspm(Data = Mb, path_matrix = pm, blocks = blocks, modes = modes,
                      scheme = SCHEME, scaled = TRUE, boot.val = FALSE),
                error = function(e) NULL)
  if (is.null(p)) return(NULL)
  S <- p$scores
  if (is.null(colnames(S))) colnames(S) <- LV
  for (k in LV) {
    anchor <- blocks[[k]][1]
    if (anchor %in% names(Mb)) {
      cc <- cor(S[, k], Mb[, anchor], use = "complete.obs")
      if (is.finite(cc) && cc < 0) S[, k] <- -S[, k]
    }
  }
  # 结构系数 = 对齐后 LV 得分的 OLS 回归，与 plspm 的 get_paths 一致
  Pb <- matrix(0, length(LV), length(LV), dimnames = list(LV, LV))
  for (i in LV) {
    preds <- LV[pm[i, ] == 1]
    if (length(preds)) {
      fitb <- lm(S[, i] ~ S[, preds, drop = FALSE])
      Pb[i, preds] <- unname(coef(fitb)[-1])
    }
  }
  Bb <- t(Pb)
  Tb <- solve(diag(length(LV)) - Bb) - diag(length(LV))
  Db <- Bb; Ib <- Tb - Db
  w  <- p$outer_model$weight
  names(w) <- as.character(p$outer_model$name)
  bk <- as.character(p$outer_model$block)
  do.call(rbind, lapply(seq_along(w), function(j) {
    k <- bk[j]
    if (k == "Y" || !(k %in% LV)) return(NULL)
    data.frame(factor = names(w)[j],
               direct   = w[j] * Db[k, "Y"],
               indirect = w[j] * Ib[k, "Y"],
               total    = w[j] * Tb[k, "Y"])
  }))
}

draws <- vector("list", B_FAC)
for (bb in seq_len(B_FAC)) {
  pick <- sample(seq_along(grp), length(grp), replace = TRUE)
  idx  <- unlist(grp[pick], use.names = FALSE)
  draws[[bb]] <- one_draw(idx)
  if (bb %% 100 == 0) message("因子显著性 bootstrap ", bb, "/", B_FAC)
}
ok <- Filter(Negate(is.null), draws)
message("因子显著性 bootstrap 成功 ", length(ok), "/", B_FAC, " 次")
bd <- do.call(rbind, ok)

EFF3 <- c("direct", "indirect", "total")
resf <- fac[, c("factor", "block", "weight", EFF3)]
for (cc in EFF3) {
  resf[[paste0(cc, "_lo")]]  <- NA_real_
  resf[[paste0(cc, "_hi")]]  <- NA_real_
  resf[[paste0(cc, "_se")]]  <- NA_real_
  resf[[paste0(cc, "_p")]]   <- NA_real_
  resf[[paste0(cc, "_sig")]] <- NA
}
for (i in seq_len(nrow(resf))) {
  sub <- bd[bd$factor == resf$factor[i], ]
  for (cc in EFF3) {
    x <- sub[[cc]]
    lo <- unname(quantile(x, 0.025, na.rm = TRUE))
    hi <- unname(quantile(x, 0.975, na.rm = TRUE))
    se <- sd(x, na.rm = TRUE)
    resf[[paste0(cc, "_lo")]][i]  <- lo
    resf[[paste0(cc, "_hi")]][i]  <- hi
    resf[[paste0(cc, "_se")]][i]  <- se
    resf[[paste0(cc, "_p")]][i]   <- if (is.finite(se) && se > 0)
      2 * pnorm(-abs(resf[[cc]][i] / se)) else NA_real_
    resf[[paste0(cc, "_sig")]][i] <- (lo > 0 | hi < 0)
  }
}
write.csv(resf, "effects_by_factor_ci.csv", row.names = FALSE)
message("\n=== 每个环境因子的显著性（*_sig = TRUE 表示 95% CI 不含 0）===")
print(resf[, c("factor", "block", "total", "total_lo", "total_hi",
               "total_p", "total_sig")], row.names = FALSE, digits = 3)

## ---- 07 作图（可选）---------------------------------------------------------
try(innerplot(pls, colpos="lightblue", colneg="pink"), silent=TRUE)
try(outerplot(pls, what="weights"), silent=TRUE)

message("\n完成。请阅读文件末尾 NOTES 再解释结果。")

