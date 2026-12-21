
rm(list = ls())
## ---- 00 配置 ----------------------------------------------------------------
DIR <- "E:/phD/分析模块/sci4综述/重新分析/global map"
OUT <- file.path(DIR, "maps")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

UNIT <- ""             # 原始文件未给出浓度单位，请按文献确认后填入，如 "mg/kg"
BASEMAP_SHP <- NULL    # 合规标准地图矢量(shp)路径；NULL 时仅用陆地/海岸线轮廓

# === 配色：改这一组即可调色，不必动下面的绘图代码 ==========================
COLORS       <- c("#2c7bb6", "#ffffbf", "#d7191c")  # 低 → 中 → 高 连续色阶
COLOR_TRANS  <- "log10"    # "identity"=线性; "log10"=对数(浓度跨数量级时更合适)
COLOR_LIMITS <- NULL       # NULL=按年平均场自适应; c(lo, hi)=固定色标范围
COLOR_BREAKS <- NULL       # NULL=自动刻度; 或如 c(0.1, 1, 10, 100)
LEGEND_TITLE <- "Sediment As"   # NULL 则隐藏色条标题
COLORBAR_LEN <- 12         # 色条长度 (cm)
COLORBAR_POS <- "bottom"   # 图例整体位置
TITLE_PREFIX <- "Sediment As concentration"

# === 点位编码 ==============================================================
POINT_STYLE   <- "filled"  # "filled"=彩色填充圆(带细边); "hollow"=彩色空心圆
# 注意：4 个文件的 depth 列经核查全为常数 3，不是可用的水深变量，
# 数据中除 value 外没有第二个数值变量。故大小编码复用 value（同一变量的
# 视觉强化，不携带独立信息）；若不需要大小编码，设为 NULL 用固定大小。
SIZE_VAR      <- "value"
SIZE_RANGE    <- c(0.8, 3.2)  # 圆大小范围
SIZE_BREAKS   <- NULL      # NULL=自动 3~4 档; 或如 c(1, 10, 100)
SIZE_TITLE    <- ""        # 大小图例标题（参考图无标题，仅刻度）
FIXED_SIZE    <- 1.8
POINT_BORDER  <- "#333333"
POINT_BORDER_WIDTH <- 0.3  # 圆圈边框线宽 (stroke)
POINT_ALPHA   <- 0.9

# === 格栅主图层：站位以格栅渲染，且仅绘制于非陆地区域 ======================
SHOW_RASTER   <- TRUE      # 主展示方式
RASTER_ALPHA  <- 1         # 主图层不透明，保证浓度色真实
RASTER_MODE   <- "idw"     # "idw"=反距离权重插值; "bin"=仅含采样点的网格填色
GRID_DEG      <- 4
IDW_POWER     <- 2
MASK_DIST_KM  <- 1500
OCEAN_CLIP_MODE <- "precise"  # "precise"=沿海精确切边(与海岸线对齐);
# "cells"=仅保留中心在海洋的整格(最保守)
SHOW_STATIONS <- FALSE     # 可选：格栅上叠加原始站位小点作位置参照
MASK_STATIONS_ON_LAND <- TRUE   # 剔除落在陆地上的站位，保证不覆盖陆地

# === 地图外观 ==============================================================
LAND_FILL     <- "white"    # 陆地区域统一白色填充
LAND_OUTLINE  <- "#555555"  # 清晰的海岸线描边
LAND_OUTLINE_WIDTH <- 0.35
FRAME_COLOR   <- "#333333"  # 罗宾逊椭圆外框
FRAME_WIDTH   <- 0.5
GRAT_COLOR    <- "grey88"   # 经纬线：极浅
GRAT_WIDTH    <- 0.25
GRAT_LON      <- c(-90, 0, 90)   # 3 条经线
GRAT_LAT      <- c(-45, 0, 45)   # 3 条纬线
LABEL_AXES    <- "ENEN"     # top/right/bottom/left：上、下边标经度，左、右边标纬度
SHOW_CAPTION  <- TRUE
SHOW_SUBTITLE <- TRUE

# === 年平均值口径（4 个时段合并为一张图）====================================
ANNUAL_MEAN_MODE <- "grid"  # "grid"=各时段独立插值后逐格等权重平均(推荐);
                            # "points"=合并全部时段站点后单次插值
MIN_PERIODS <- 1            # grid 模式下，网格至少需有几个时段有值才显示
ANNUAL_TAG <- "2007-2026 annual mean"   # 单图标题后缀

need <- c("sf", "ggplot2", "rnaturalearth")
miss <- need[!vapply(need, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
if (length(miss))
  stop("请先安装: install.packages(c(", paste(sprintf("'%s'", miss), collapse=","), "))")
library(sf); library(ggplot2)

ROBIN <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# 陆地面数据多源获取。ne_land() 在新版 rnaturalearth 中改为联网下载，
# 离线/受限环境下会失败并被 tryCatch 吞成 NULL，导致白色陆地图层拿不到
# 面几何、格栅渲染到陆地上。这里按优先级尝试三个源，并返回实际生效的
# 源名称，便于在控制台直接确认。
load_land_polygons <- function(crs_target) {
  g <- NULL; src <- NULL
  
  # 源 1：rnaturalearthdata 包内 110m land（本地数据，无需联网）
  if (requireNamespace("rnaturalearthdata", quietly = TRUE)) {
    e <- environment()
    z <- tryCatch({
      utils::data("land", package = "rnaturalearthdata", envir = e)
      get("land", envir = e)
    }, error = function(e2) NULL)
    if (!is.null(z)) {
      g <- tryCatch(st_as_sf(z), error = function(e2) NULL)
      if (!is.null(g)) src <- "rnaturalearthdata::land (本地 110m)"
    }
  }
  
  # 源 2：新版 rnaturalearth 在线下载 110m land（需联网）
  if (is.null(g)) {
    z <- tryCatch(rnaturalearth::ne_download(scale = 110, type = "land",
                                             category = "physical",
                                             returnclass = "sf"),
                  error = function(e2) NULL)
    if (!is.null(z) && inherits(z, "sf")) {
      g <- z; src <- "rnaturalearth::ne_download(land, 110m)"
    }
  }
  
  # 源 3：ne_countries 面合并；仅用于掩膜与白色陆地填充，图上不绘制国界
  if (is.null(g)) {
    z <- tryCatch(rnaturalearth::ne_countries(scale = 110, returnclass = "sf"),
                  error = function(e2) NULL)
    if (!is.null(z)) {
      g <- tryCatch(st_sf(geometry = st_union(st_geometry(z))),
                    error = function(e2) NULL)
      if (!is.null(g)) src <- "ne_countries 面合并 (仅掩膜, 未绘制国界)"
    }
  }
  
  if (is.null(g)) return(NULL)
  gg <- st_make_valid(st_transform(st_geometry(g), crs_target))
  if (any(st_geometry_type(gg) == "GEOMETRYCOLLECTION"))
    gg <- st_collection_extract(gg, "POLYGON", warn = FALSE)
  gg <- gg[!st_is_empty(gg)]
  if (!length(gg)) return(NULL)
  list(geom = gg, source = src)
}

LAND_SRC <- load_land_polygons(ROBIN)
if (is.null(LAND_SRC))
  stop("无法获取陆地面数据。请任选其一后重试:\n",
       "  install.packages('rnaturalearthdata')  # 推荐, 本地数据无需联网\n",
       "  或保证可联网以使用 rnaturalearth::ne_download()\n",
       "  或把 BASEMAP_SHP 指向带审图号的标准地图矢量")
message("陆地面数据源: ", LAND_SRC$source)

## ---- 01 底图（合规处理）-----------------------------------------------------
# 不使用 ne_countries() / maps::world 等国界数据绘制国界：其国界、台湾与
# 南海诸岛的表示不符合我国国家标准。这里只画陆地/海岸线轮廓，不标国家名。
load_basemap <- function() {
  if (!is.null(BASEMAP_SHP) && file.exists(BASEMAP_SHP)) {
    shp <- st_read(BASEMAP_SHP, quiet = TRUE)
    return(list(data = st_transform(shp, ROBIN),
                source = "自然资源部标准地图（用户提供，带审图号）"))
  }
  list(data = st_sf(geometry = LAND_SRC$geom),
       source = paste0("Natural Earth 110m 陆地轮廓 (", LAND_SRC$source,
                       "; 未绘制国界)"))
}
bm <- load_basemap()

## ---- 01b 罗宾逊外框 / 经纬线 / 陆地掩膜 ------------------------------------
# 外框：沿 ±90 纬线与 ±180 经线构造全球边界，投影后即椭圆状外框
make_robin_frame <- function() {
  n <- 200
  m <- rbind(
    cbind(seq(-180, 180, length.out = n), rep(90, n)),
    cbind(rep(180, n / 2), seq(90, -90, length.out = n / 2)),
    cbind(seq(180, -180, length.out = n), rep(-90, n)),
    cbind(rep(-180, n / 2), seq(-90, 90, length.out = n / 2)))
  st_transform(st_sfc(st_linestring(m), crs = st_crs(4326)), ROBIN)
}
ROBIN_FRAME <- make_robin_frame()

# 自绘经纬网：严格只画 3 经线 + 3 纬线，不调用 st_graticule()，
# 避免它额外生成边界线；coord_sf 的自动 graticule 由 panel.grid.major 关闭。
make_grat <- function(lons, lats) {
  n <- 100
  L <- list()
  for (lo in lons) L[[length(L) + 1]] <-
    st_linestring(cbind(rep(lo, n), seq(-90, 90, length.out = n)))
  for (la in lats) L[[length(L) + 1]] <-
    st_linestring(cbind(seq(-180, 180, length.out = n), rep(la, n)))
  st_sfc(L, crs = st_crs(4326))
}
GRAT_R <- st_sf(geometry = st_transform(make_grat(GRAT_LON, GRAT_LAT), ROBIN))

# 陆地几何（罗宾逊平面）：复用 load_land_polygons() 已探测到的面几何，
# 不再单独调用 ne_land()；只保留面，避免 st_union / st_difference 在
# 投影后产生 GEOMETRYCOLLECTION 或自相交，导致海洋掩膜静默失效。
LAND_R <- LAND_SRC$geom
if (is.null(LAND_R) || !length(LAND_R))
  stop("陆地掩膜不可用: 陆地面几何为空")
LAND_UNION_R <- local({
  u <- st_union(LAND_R)
  if (any(st_geometry_type(u) == "GEOMETRYCOLLECTION"))
    u <- st_collection_extract(u, "POLYGON", warn = FALSE)
  st_make_valid(u[!st_is_empty(u)])
})

# --- 格栅网格 ---------------------------------------------------------------
make_global_grid <- function(deg) {
  bb <- st_bbox(c(xmin = -180, xmax = 180, ymin = -90, ymax = 90), crs = st_crs(4326))
  g <- st_make_grid(st_as_sfc(bb), cellsize = c(deg, deg), square = TRUE)
  st_sf(id = seq_along(g), geometry = g)
}
GRID <- st_transform(make_global_grid(GRID_DEG), ROBIN)
GRID_CENT <- st_coordinates(st_centroid(GRID))

# 海洋面 = 全球矩形 - 陆地，其内边界即投影后的海岸线
OCEAN_R <- local({
  box <- st_as_sfc(st_bbox(GRID))
  oc <- st_make_valid(st_difference(box, LAND_UNION_R))
  if (any(st_geometry_type(oc) == "GEOMETRYCOLLECTION"))
    oc <- st_collection_extract(oc, "POLYGON", warn = FALSE)
  oc[!st_is_empty(oc)]
})
# 运行时断言：全球陆地约占 29%，海洋面应明显小于全球矩形。
# 占比接近 100% 说明陆地根本没被扣除，立即中止，不再静默出坏图。
FRAC_OCEAN <- as.numeric(sum(st_area(OCEAN_R)) /
                           st_area(st_as_sfc(st_bbox(GRID))))
message("海洋掩膜检查: 海洋面占全球矩形 ", sprintf("%.1f%%", 100 * FRAC_OCEAN))
if (!is.finite(FRAC_OCEAN) || FRAC_OCEAN > 0.92)
  stop("陆地掩膜疑似失效 (海洋占比 ", sprintf("%.1f%%", 100 * FRAC_OCEAN),
       "), 已中止以免格栅渲染到陆地")
fill_grid <- function(pts_r, coords_pts) {
  val <- rep(NA_real_, nrow(GRID))
  if (RASTER_MODE == "bin") {
    hit <- st_intersects(GRID, pts_r)
    for (i in seq_along(hit))
      if (length(hit[[i]])) val[i] <- mean(pts_r$value[hit[[i]]])
  } else {
    d <- sqrt(outer(GRID_CENT[, 1], coords_pts[, 1], "-")^2 +
                outer(GRID_CENT[, 2], coords_pts[, 2], "-")^2)
    mind <- apply(d, 1, min)
    w <- 1 / (pmax(d, 1)^IDW_POWER)
    val <- as.numeric((w %*% pts_r$value) / rowSums(w))
    val[mind > MASK_DIST_KM * 1000] <- NA_real_
  }
  val
}
# 两层保证格栅只落在非陆地区域：
#  (1) 中心落在陆地的整格先剔除，陆地内部绝不出现规则矩形色块；
#  (2) 剩余沿海格子与 OCEAN_R 精确求交，其内边界即海岸线，故边界与
#      陆海分界共线；再对碎片代表点做一次陆地复核（宁可少画不可越界）。
# 注意 (1) 不会产生锯齿白边：深入陆地的格子本就应全白，而沿海格子
# 中心在海洋，仍由 (2) 沿海岸线切成不规则形状。
clip_to_ocean <- function(x) {
  cen0 <- st_centroid(st_geometry(x))
  sea <- lengths(st_intersects(cen0, LAND_UNION_R)) == 0
  n_land_cell <- sum(!sea)
  x <- x[sea, , drop = FALSE]
  
  # 最保守模式：不做几何求交，只保留中心在海洋的整格；
  # 越界的格子角由上层白色陆地图层盖住，绝不渲染到陆地。
  if (OCEAN_CLIP_MODE == "cells") {
    message("  海洋裁剪(cells 模式): 陆地格剔除 ", n_land_cell,
            ", 保留 ", nrow(x), " 个中心在海洋的整格")
    return(x)
  }
  
  out <- st_intersection(x, OCEAN_R)
  out <- out[!st_is_empty(out), , drop = FALSE]
  # 求交可能产生含线/点碎片的 GEOMETRYCOLLECTION，只保留面，
  # 避免 geom_sf 把零维/一维碎片画成多余线条
  if (any(st_geometry_type(out) == "GEOMETRYCOLLECTION"))
    out <- st_collection_extract(out, "POLYGON", warn = FALSE)
  out <- out[!st_is_empty(out), , drop = FALSE]
  
  rep_pt <- st_point_on_surface(st_geometry(out))
  bad <- lengths(st_intersects(rep_pt, LAND_UNION_R)) > 0
  if (any(bad)) out <- out[!bad, , drop = FALSE]
  message("  海洋裁剪: ", nrow(x) + n_land_cell, " 格 -> 陆地格剔除 ",
          n_land_cell, ", 沿海精确切边后 ", nrow(out), " 个海洋多边形",
          " (陆上碎片复核剔除 ", sum(bad), " 个)")
  out
}
# 关键点 1：栅格多边形必须用 color = NA 关闭边界。仅写 linewidth = 0
#   在多数设备上仍会渲染成 1 像素线，叠加求交后的细碎多边形即成"满屏黑网格"。
# 关键点 2：格栅不画自身边界线，陆海分界统一由上方 LAND_DRAW 的海岸线
#   描边表达；两者共用 LAND_UNION_R 几何，故边界共线、不会遮挡或越界。
draw_raster <- function(x)
  geom_sf(data = x, aes(fill = value), color = NA, linewidth = 0,
          alpha = RASTER_ALPHA, na.rm = TRUE)

# 白色陆地覆盖层必须是面，否则 fill 不生效、格栅会渲染到陆地上
if (!all(st_geometry_type(LAND_UNION_R) %in% c("POLYGON", "MULTIPOLYGON")))
  stop("陆地覆盖层不是面几何，无法白色填充，已中止")
LAND_DRAW <- st_sf(geometry = LAND_UNION_R)

## ---- 02 读取与坐标清洗 ------------------------------------------------------
# 4 个文件编码不一致（22-26.txt 为 GBK/ANSI，其余 UTF-8），逐一尝试
read_one <- function(path) {
  for (enc in c("UTF-8-BOM", "GBK")) {
    z <- tryCatch(read.table(path, header = TRUE, sep = "\t", quote = "",
                             comment.char = "", fileEncoding = enc,
                             check.names = FALSE, stringsAsFactors = FALSE),
                  error = function(e) NULL)
    if (!is.null(z) && all(c("longitude", "latitude", "value") %in% names(z))) {
      attr(z, "enc") <- enc
      return(z)
    }
  }
  stop("无法读取: ", path)
}

# 解析坐标：(1) 纯数字; (2) 带方向后缀或多余 ′; (3) 度分格式(° 编码损坏为 ?)。
# 超出经度 180 / 纬度 90 一律置 NA，不猜测。
parse_coord <- function(s, limit) {
  x <- trimws(as.character(s))
  inferred <- rep(FALSE, length(x))
  
  has_dm <- grepl("?", x, fixed = TRUE)
  if (any(has_dm)) {
    m <- strcapture("^\\s*(-?[0-9]+)\\?([0-9]+(?:\\.[0-9]+)?)′?\\s*([NSEWnsew])?\\s*$",
                    x[has_dm], data.frame(d = character(), m = character(), dir = character()))
    v <- suppressWarnings(as.numeric(m$d) + as.numeric(m$m) / 60)
    d <- toupper(m$dir); d[is.na(d)] <- ""
    v[d %in% c("S", "W")] <- -abs(v[d %in% c("S", "W")])
    v[d %in% c("N", "E")] <-  abs(v[d %in% c("N", "E")])
    x[has_dm] <- ifelse(is.na(v), NA_character_, as.character(v))
    inferred[has_dm] <- !is.na(v)
  }
  
  m2 <- strcapture("^\\s*(-?[0-9]+(?:\\.[0-9]+)?)\\s*′?\\s*([NSEWnsew])?\\s*$",
                   x, data.frame(num = character(), dir = character()))
  v2 <- suppressWarnings(as.numeric(m2$num))
  d2 <- toupper(m2$dir); d2[is.na(d2)] <- ""
  v2[d2 %in% c("S", "W")] <- -abs(v2[d2 %in% c("S", "W")])
  v2[d2 %in% c("N", "E")] <-  abs(v2[d2 %in% c("N", "E")])
  
  bad <- !is.na(v2) & abs(v2) > limit
  v2[bad] <- NA_real_
  list(value = v2, inferred = inferred, out_of_range = bad)
}

## ---- 03 色标构造（fill / colour 两套共用同一组配色参数）--------------------
value_scale <- function(kind) {
  sc <- if (kind == "fill") scale_fill_gradientn else scale_color_gradientn
  args <- list(
    colours = COLORS,
    trans = COLOR_TRANS,
    na.value = "transparent",
    guide = guide_colourbar(
      title = LEGEND_TITLE,
      title.position = "top",
      barwidth = grid::unit(COLORBAR_LEN, "cm"),
      barheight = grid::unit(0.35, "cm"),
      frame.colour = "grey60",
      ticks.colour = "grey30"))
  if (!is.null(COLOR_LIMITS)) {
    args$limits <- COLOR_LIMITS
    args$oob <- scales::squish
  }
  if (!is.null(COLOR_BREAKS)) args$breaks <- COLOR_BREAKS
  do.call(sc, args)
}

## ---- 04 多时段读取 -> 2007-2026 年平均场 -> 单图绘制 ----------------------
# 原逻辑：4 个时段文件各自出一张图。现改为每个时段先按原有插值参数
# 生成浓度场，再逐格等权重平均得到 2007-2026 年平均浓度场，只画一张图。
# 绘图样式(配色/字体/坐标轴/图例/主题)与栅格掩膜逻辑均未改动。
files <- list.files(DIR, pattern = "\\.txt$", full.names = TRUE)
if (!length(files)) stop("目录下没有 .txt 文件: ", DIR)
reports <- list(); summaries <- list()
period_grids <- list(); period_pts <- list(); period_pts_plot <- list()

for (f in files) {
  tag <- sub("\\.txt$", "", basename(f))
  z <- read_one(f)
  lo <- parse_coord(z$longitude, 180)
  la <- parse_coord(z$latitude, 90)
  v  <- suppressWarnings(as.numeric(trimws(as.character(z$value))))
  
  # 清洗报告：记录每一处非直接数值的坐标
  for (col in c("longitude", "latitude")) {
    src <- if (col == "longitude") lo else la
    idx <- which(src$inferred | src$out_of_range |
                   (is.na(src$value) & !is.na(z[[col]])))
    if (length(idx)) reports[[length(reports) + 1]] <- data.frame(
      file = basename(f), station = z$station[idx], column = col,
      raw = as.character(z[[col]][idx]),
      parsed = src$value[idx],
      reason = ifelse(src$inferred[idx], "度分格式推断(需核对)",
                      ifelse(src$out_of_range[idx], "超出坐标范围,置NA", "无法解析,置NA")))
  }
  
  # 大小编码变量：不存在或全不可解析时回退为固定大小
  sz_all <- rep(NA_real_, nrow(z))
  if (!is.null(SIZE_VAR) && SIZE_VAR %in% names(z))
    sz_all <- suppressWarnings(as.numeric(trimws(as.character(z[[SIZE_VAR]]))))
  
  ok <- !is.na(lo$value) & !is.na(la$value) & !is.na(v)
  pts <- data.frame(station = z$station[ok], lon = lo$value[ok],
                    lat = la$value[ok], value = v[ok], sz = sz_all[ok])
  use_size <- !is.null(SIZE_VAR) && any(is.finite(pts$sz))
  if (!is.null(SIZE_VAR) && !use_size)
    message(tag, ": 大小变量 ", SIZE_VAR, " 不可用，改用固定点大小")
  
  pts_sf <- st_as_sf(pts, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  pts_r  <- st_transform(pts_sf, ROBIN)
  pts_r$val <- pts_r$value     # 固定列名，避免 aes() 里的动态列名
  coords_pts <- st_coordinates(pts_r)
  
  # 掩膜：陆地上的站位不显示
  n_station_land <- 0
  pts_plot <- pts_r
  if (MASK_STATIONS_ON_LAND && !is.null(LAND_UNION_R)) {
    onland <- lengths(st_intersects(pts_r, LAND_UNION_R)) > 0
    n_station_land <- sum(onland)
    pts_plot <- pts_r[!onland, ]
  }
  
  # 每个时段独立的浓度场（沿用原有 RASTER_MODE / IDW_POWER / MASK_DIST_KM）
  period_grids[[tag]] <- fill_grid(pts_r, coords_pts)
  period_pts[[tag]] <- pts_r
  period_pts_plot[[tag]] <- pts_plot
  
  summaries[[tag]] <- data.frame(file = basename(f), n_input = nrow(z),
                                 n_plotted = nrow(pts), n_dropped = nrow(z) - nrow(pts),
                                 value_min = min(pts$value), value_max = max(pts$value),
                                 n_station_on_land = n_station_land,
                                 encoding = attr(z, "enc"))
}

# --- 2007-2026 年平均浓度场 ------------------------------------------------
# "grid"：先各时段独立插值，再逐格等权重平均。4 个时段均为 5 年，
#   故等价于 20 年年平均，且避免各时段站点数差异(238/239/158/95)主导结果。
# "points"：合并全部时段站点后做一次插值，点数多的时段权重更大。
pts_all <- do.call(rbind, period_pts)
pts_plot_all <- do.call(rbind, period_pts_plot)
if (ANNUAL_MEAN_MODE == "grid") {
  gm <- do.call(cbind, period_grids)
  np <- rowSums(!is.na(gm))
  annual_val <- ifelse(np >= MIN_PERIODS, rowMeans(gm, na.rm = TRUE), NA_real_)
  annual_val[!is.finite(annual_val)] <- NA_real_
  message("年平均场(grid): ", length(period_grids), " 个时段逐格等权重平均; ",
          "有值网格 ", sum(!is.na(annual_val)), "/", nrow(GRID),
          "; 最少有值时段数 ", MIN_PERIODS)
} else {
  annual_val <- fill_grid(pts_all, st_coordinates(pts_all))
  message("年平均场(points): 合并 ", nrow(pts_all), " 个站点后单次插值")
}

# 格栅主图层：年平均场赋值后，精确裁到海洋面
grid_plot <- NULL
if (SHOW_RASTER) {
  grid_plot <- GRID
  grid_plot$value <- annual_val
  grid_plot <- clip_to_ocean(grid_plot)
}

cap <- if (SHOW_CAPTION) {
  base <- paste0("底图: ", bm$source, " (未绘制国界); 格栅仅绘制于海洋, ",
                 "陆地白色填充; 正式发表请用带审图号标准地图 (bzdt.ch.mnr.gov.cn)")
  if (SHOW_RASTER)
    paste0(base, "\n2007-2026 年平均浓度场 (", length(period_grids),
           " 个时段等权重平均); 栅格为 ", toupper(RASTER_MODE),
           " 插值示意, 非实测浓度面; 距采样点 > ", MASK_DIST_KM, " km 的网格留白")
  else base
} else NULL

p <- ggplot()

# 图层 1：格栅（已裁到海洋面，边界与海岸线共线；自身不画边界线）
if (SHOW_RASTER && !is.null(grid_plot))
  p <- p + draw_raster(grid_plot) + value_scale("fill")

# 图层 2：陆地白色填充 + 清晰海岸线描边，画在格栅之上。
# 描边与格栅的裁切边界共用 LAND_UNION_R 几何，严格对齐，不越界、不遮挡。
p <- p +
  geom_sf(data = LAND_DRAW, fill = LAND_FILL, color = LAND_OUTLINE,
          linewidth = LAND_OUTLINE_WIDTH) +
  # 图层 3：稀疏经纬线（仅 3 经线 + 3 纬线）
  geom_sf(data = GRAT_R, fill = NA, color = GRAT_COLOR,
          linewidth = GRAT_WIDTH) +
  # 图层 4：罗宾逊椭圆外框（不是长方形边框）
  geom_sf(data = ROBIN_FRAME, fill = NA, color = FRAME_COLOR,
          linewidth = FRAME_WIDTH)

# 图层 5（可选）：原始站位小点作位置参照，不改变格栅的数据含义
if (SHOW_STATIONS) {
  pts_plot <- pts_plot_all
  use_size <- !is.null(SIZE_VAR) && any(is.finite(pts_plot$sz))
  if (POINT_STYLE == "hollow") {
    p <- p + value_scale("colour")
    if (use_size) {
      p <- p +
        geom_sf(data = pts_plot, aes(colour = val, size = sz), shape = 1,
                stroke = 0.5, alpha = POINT_ALPHA) +
        scale_size_continuous(name = SIZE_TITLE, range = SIZE_RANGE,
                              breaks = SIZE_BREAKS,
                              guide = guide_legend(title.position = "top",
                                                   override.aes = list(shape = 1,
                                                                       alpha = 1)))
    } else {
      p <- p + geom_sf(data = pts_plot, aes(colour = val), shape = 1,
                       size = FIXED_SIZE, stroke = 0.5, alpha = POINT_ALPHA)
    }
  } else {
    # filled 样式与格栅共用 value_scale("fill")，不重复添加色标
    if (use_size) {
      p <- p +
        geom_sf(data = pts_plot, aes(fill = val, size = sz), shape = 21,
                color = POINT_BORDER, stroke = POINT_BORDER_WIDTH,
                alpha = POINT_ALPHA) +
        scale_size_continuous(name = SIZE_TITLE, range = SIZE_RANGE,
                              breaks = SIZE_BREAKS,
                              guide = guide_legend(title.position = "top",
                                                   override.aes = list(shape = 21,
                                                                       fill = "white",
                                                                       colour = POINT_BORDER,
                                                                       alpha = 1)))
    } else {
      p <- p + geom_sf(data = pts_plot, aes(fill = val), shape = 21,
                       color = POINT_BORDER, stroke = POINT_BORDER_WIDTH,
                       size = FIXED_SIZE, alpha = POINT_ALPHA)
    }
  }
}   # 结束 SHOW_STATIONS

p <- p +
  scale_x_continuous(breaks = GRAT_LON) +
  scale_y_continuous(breaks = GRAT_LAT) +
  coord_sf(crs = ROBIN, default_crs = st_crs(4326), expand = FALSE,
           label_axes = LABEL_AXES) +
  labs(title = paste0(TITLE_PREFIX, " — ", ANNUAL_TAG),
       subtitle = if (SHOW_SUBTITLE) {
         vfin <- annual_val[is.finite(annual_val)]
         if (length(vfin))
           sprintf("n = %d sampling sites; range %.4g–%.4g",
                   nrow(pts_all), min(vfin), max(vfin))
         else sprintf("n = %d sampling sites", nrow(pts_all))
       } else NULL,
       caption = cap, x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.border = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        # 关闭 coord_sf 自动 graticule 线，四边刻度标签仍由 label_axes 提供
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(size = 8, color = "grey30"),
        plot.title = element_text(hjust = 0.5, size = 14, face = "plain"),
        plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
        legend.background = element_rect(fill = "white", color = NA),
        legend.key = element_rect(fill = "white", color = NA),
        legend.position = COLORBAR_POS,
        legend.box = "horizontal",
        legend.justification = "center",
        legend.direction = "horizontal",
        plot.caption = element_text(size = 7, color = "grey45", hjust = 0),
        plot.caption.position = "plot")

fp <- file.path(OUT, "map_2007-2026_annual_mean")
ggsave(paste0(fp, ".png"), p, width = 11, height = 6.5, dpi = 300, bg = "white")
ggsave(paste0(fp, ".pdf"), p, width = 11, height = 6.5, bg = "white")
message("已输出 ", basename(fp), ".png / .pdf  (n=", nrow(pts_all), " 站点, ",
        length(period_grids), " 个时段年平均)")

rep_df <- if (length(reports)) do.call(rbind, reports) else
  data.frame(file = character(), station = character(), column = character(),
             raw = character(), parsed = numeric(), reason = character())
write.csv(rep_df, file.path(OUT, "cleaning_report.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")
write.csv(do.call(rbind, summaries), file.path(OUT, "plot_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
message("\n清洗报告: ", file.path(OUT, "cleaning_report.csv"))
message("汇总: ", file.path(OUT, "plot_summary.csv"))
p
