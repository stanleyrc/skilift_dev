#' @name sc_gene_depth
#' @title sc_gene_depth
#' @description
#'
#' Copies of each gene in each cell from raw read counts, independent of any
#' genome graph: reads over the gene (widened to at least min_window) divided by
#' the median of normal cells in the same bins, on the scale of the cell's ploidy.
#' Raw counts, not the dryclean foreground: in GC-rich places the foreground
#' of single cells can sit at half its true level, and a graph fitted on it puts
#' one copy at CN 0. A gene with few readable bins keeps usable_kb small and must be
#' read as "no data", never as zero (see inst/python/gos_single_cell/gos_sc_homdel_depth.py).
#' On X the copies are relative to the patient's own normal cells, so the single X of a male reads as the full level.
#'
#' @param cells data.table: pair, patient, normal (logical), ploidy, and cov_col (path of a 1-kb coverage rds with field)
#' @param genes data.table: gene, chr, start, end (no chr prefix)
#' @param out output tsv: pair, gene, copies (whole gene), min_copies (emptiest full 50-kb piece, or the gene itself if shorter), usable_kb
#' @param cov_col column of cells holding the coverage path
#' @param field raw count column of the coverage
#' @param mask optional rds / GRanges of bins to leave out
#' @param min_window genes are widened to this width (bp)
#' @param min_kb readable bins a 50-kb piece needs to count for min_copies
#' @param min_normals normals of the same patient needed; below that all normals given are used
#' @param cores parallel processes
#' @return the table (invisibly)
#' @export
sc_gene_depth <- function(cells, genes, out = NULL, cov_col = "tumor_dryclean_cov_1kb", field = "input.read.counts",
                          mask = NULL, min_window = 5e4, min_kb = 20, min_normals = 10, cores = 1) {
    cells <- data.table::copy(data.table::as.data.table(cells)); genes <- data.table::as.data.table(genes)
    cells <- cells[!is.na(get(cov_col)) & file.exists(get(cov_col))]
    nochr <- function(x) sub("^chr", "", as.character(x))
    grid <- readRDS(cells[[cov_col]][1])
    chr <- nochr(GenomicRanges::seqnames(grid)); bin_start <- GenomicRanges::start(grid)
    masked <- rep(FALSE, length(chr))
    if (!is.null(mask)) {
        if (is.character(mask)) mask <- readRDS(mask)
        masked <- IRanges::overlapsAny(GenomicRanges::GRanges(chr, IRanges::ranges(grid)),
                                       GenomicRanges::GRanges(nochr(GenomicRanges::seqnames(mask)), IRanges::ranges(mask)))
    }
    auto <- which(chr %in% 1:22 & !masked)
    pad <- pmax(0, min_window - (genes$end - genes$start)) / 2
    hit <- as.data.frame(GenomicRanges::findOverlaps(
        GenomicRanges::GRanges(genes$chr, IRanges::IRanges(pmax(1, round(genes$start - pad)), round(genes$end + pad))),
        GenomicRanges::GRanges(chr, IRanges::ranges(grid))))
    hit <- hit[!masked[hit$subjectHits], ]
    ## to see a deletion of part of a gene: every full 50-kb piece, in steps of 25 kb and one at the end, and the gene itself if it is
    ## shorter. Never a cut-off rest at the edge: 20-25 kb are empty by amplification dropout far more often than 50 kb.
    from <- round(genes$start - pad); to <- round(genes$end + pad)
    win <- data.table::rbindlist(lapply(seq_len(nrow(genes)), function(g) {
        w <- unique(c(seq(from[g], max(from[g], to[g] - 5e4), by = 2.5e4), max(from[g], to[g] - 5e4)))
        x <- data.table::data.table(g = g, from = w, to = pmin(w + 5e4, to[g]))
        if (pad[g] > 0) x <- rbind(x, data.table::data.table(g = g, from = genes$start[g], to = genes$end[g]))
        x
    }))
    off <- bin_start[hit$subjectHits]; by_gene <- split(seq_len(nrow(hit)), factor(hit$queryHits, seq_len(nrow(genes))))
    pieces <- data.table::rbindlist(lapply(seq_len(nrow(win)), function(k) {
        i <- by_gene[[win$g[k]]]
        data.table::data.table(i = i[off[i] + 999 >= win$from[k] & off[i] < win$to[k]], piece = k)
    }))
    bins <- sort(unique(hit$subjectHits)); hit$b <- match(hit$subjectHits, bins)
    read1 <- function(f) {
        x <- readRDS(f)
        if (length(x) != length(chr) || any(GenomicRanges::start(x) != bin_start)) stop("bins differ from the first cell: ", f)
        v <- S4Vectors::mcols(x)[[field]]
        v[!is.finite(v)] <- 0
        v[bins] / mean(v[auto])
    }
    depth <- parallel::mclapply(cells[[cov_col]], read1, mc.cores = cores, mc.preschedule = FALSE)
    bad <- vapply(depth, function(x) !is.numeric(x), logical(1))
    if (any(bad)) stop(sum(bad), " coverage files failed, first: ", cells[[cov_col]][which(bad)[1]])
    med <- function(i) apply(do.call(cbind, depth[i]), 1, stats::median)
    is_normal <- cells$normal %in% TRUE
    if (!any(is_normal)) stop("no normal cell to compare with")
    all_ref <- NULL; ref <- list()
    for (p in unique(cells$patient)) {
        own <- which(is_normal & cells$patient == p)
        if (length(own) >= min_normals) ref[[p]] <- med(own)
        else { if (is.null(all_ref)) all_ref <- med(which(is_normal)); ref[[p]] <- all_ref }
    }
    res <- data.table::rbindlist(lapply(seq_len(nrow(cells)), function(i) {
        r <- ref[[cells$patient[i]]]
        ok <- r[hit$b] >= 0.3 & r[hit$b] <= 3
        x <- data.table::data.table(g = hit$queryHits, d = depth[[i]][hit$b], r = r[hit$b], ok = ok)
        s <- x[ok == TRUE, .(copies = sum(d) / sum(r), kb = .N), by = g]
        m <- cbind(x[pieces$i], piece = pieces$piece)[ok == TRUE, .(copies = sum(d) / sum(r), kb = .N), by = .(g, piece)][kb >= min_kb, .(low = min(copies)), by = g]
        k <- match(seq_len(nrow(genes)), s$g); km <- match(seq_len(nrow(genes)), m$g)
        data.table::data.table(pair = cells$pair[i], gene = genes$gene, copies = round(s$copies[k] * cells$ploidy[i], 3),
                               min_copies = round(m$low[km] * cells$ploidy[i], 3),
                               usable_kb = ifelse(is.na(k), 0L, s$kb[k]))
    }))
    if (!is.null(out)) data.table::fwrite(res, out, sep = "\t")
    invisible(res)
}
