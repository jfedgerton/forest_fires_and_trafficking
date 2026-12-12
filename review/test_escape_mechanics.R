# Synthetic checks of fixest/data.table behaviour relied on by replication/escape (seed 123)
suppressPackageStartupMessages({library(data.table); library(fixest)})
set.seed(123)
cat("fixest", as.character(packageVersion("fixest")), "\n")
n_m <- 40; n_t <- 12
d <- CJ(code_muni = 1100000L + 1:n_m, t = 1:n_t)
d[, yq := paste0("Q", t)]
d[, vpd := rnorm(.N)]
d[, esc := pmax(0, 0.5*vpd + rnorm(.N))]
d[, y := rpois(.N, exp(-1 + 0.3*esc))]
d[code_muni <= 1100005L, y := 0L]           # 5 all-zero munis
d <- rbind(d, data.table(code_muni=1100999L, t=1L, yq="Q1", vpd=0.1, esc=0.2, y=1L)) # singleton muni
d[c(3, 50), vpd := NA]                      # 2 NA instrument rows

# T1: feols default vs fixef.rm="none": singleton removed by default?
m1 <- feols(y ~ esc | code_muni + yq, d); m2 <- feols(y ~ esc | code_muni + yq, d, fixef.rm = "none")
cat("T1 feols nobs default / none:", nobs(m1), nobs(m2), " coef equal:", isTRUE(all.equal(coef(m1), coef(m2))), "\n")
# T2: fepois default vs none
p1 <- fepois(y ~ esc | code_muni + yq, d); p2 <- tryCatch(fepois(y ~ esc | code_muni + yq, d, fixef.rm = "none"), error=function(e) e)
cat("T2 fepois nobs default:", nobs(p1), " none:", if (inherits(p2,"error")) conditionMessage(p2) else nobs(p2), "\n")
if (!inherits(p2,"error")) cat("   coef default / none:", coef(p1), coef(p2), "\n")
# T3: residuals length with NA instrument -> := assignment
fs <- feols(esc ~ vpd | code_muni + yq, d)
cat("T3 nrow:", nrow(d), " length(residuals):", length(residuals(fs)), "\n")
r <- tryCatch({d2 <- copy(d); d2[, res := residuals(fs)]; "assigned OK"}, error=function(e) paste("ERROR:", conditionMessage(e)))
cat("   ", r, "\n")
# T4: bootstrap block: tryCatch(error=function(e){}) swallows -> all NA
bm <- rep(NA_real_, 5)
for (b in 1:5) tryCatch({bd <- copy(d); f <- feols(esc ~ vpd | code_muni + yq, bd); bd[, rr := residuals(f)]; bm[b] <- 1}, error=function(e){})
cat("T4 bootstrap valid draws:", sum(!is.na(bm)), "/5; sd:", sd(bm, na.rm=TRUE), "\n")
# T5: duplicated munis with shared code_muni FE vs unique boot_id FE give identical coefs
dd <- d[!is.na(vpd)]
bk <- data.table(code_muni = sample(unique(dd$code_muni), replace=TRUE)); bk[, boot_id := .I]
bd <- dd[bk, on="code_muni", allow.cartesian=TRUE]
c1 <- coef(fepois(y ~ esc | code_muni + yq, bd)); c2 <- coef(fepois(y ~ esc | boot_id + yq, bd))
cat("T5 shared-FE vs boot_id-FE coef:", c1, c2, "\n")
# T6: merge with overlapping non-key column -> suffixes; fill loop skips
pa <- data.table(code_muni=1:3, year=2012L, quarter=1L, escaped_area_km2=9)
es <- data.table(code_muni=1:2, year=2012L, quarter=1L, escaped_area_km2=c(1,2))
mm <- merge(pa, es, by=c("code_muni","year","quarter"), all.x=TRUE)
cat("T6 merged names:", names(mm), "\n")
# T7: all-zero regressor (e.g. 6- vs 7-digit key mismatch) -> error swallowed
d[, z := 0]
r7 <- tryCatch(feols(y ~ z | code_muni + yq, d), error=function(e) paste("ERROR:", conditionMessage(e)))
cat("T7:", if (is.character(r7)) r7 else "estimated", "\n")
# T8: merge with duplicated right key grows rows
es2 <- rbind(es, es[1]); mm2 <- merge(pa, es2, by=c("code_muni","year","quarter"), all.x=TRUE)
cat("T8 rows left:", nrow(pa), " merged:", nrow(mm2), "\n")
# T9: AR grid truncation: accepted set touching endpoints reported as bounded CI
grid <- seq(-1, 1, length.out=5); pv <- c(.3,.4,.5,.4,.3); inci <- grid[pv > .05]
cat("T9 AR CI reported:", min(inci), max(inci), "(all grid points accepted -> really unbounded/wider)\n")
# T10: sys.frame(1)$ofile under Rscript
cat("T10 ofile:", deparse(tryCatch(sys.frame(1)$ofile, error=function(e) "ERROR")), "\n")
