## synthetic coverage only: 1-kb bins on two small chromosomes
test_that("sc_gene_depth counts copies from raw reads and says when there is nothing to read", {
    dir <- tempfile("depth"); dir.create(dir)
    gr <- GenomicRanges::GRanges(rep(c("1", "2"), each = 2000), IRanges::IRanges(rep(0:1999 * 1000 + 1, 2), width = 1000))
    chr <- as.character(GenomicRanges::seqnames(gr)); pos <- GenomicRanges::start(gr)
    dead <- chr == "2" & pos > 1.5e6 & pos <= 1.6e6                       # no reads in any cell: unreadable
    one <- function(name, cn) {
        x <- gr; x$input.read.counts <- 100 * cn; x$input.read.counts[dead] <- 0
        x$foreground <- x$input.read.counts * ifelse(chr == "2", 0.4, 1)   # a normalization that halves one chromosome
        f <- file.path(dir, paste0(name, ".rds")); saveRDS(x, f); f
    }
    two <- rep(2, length(gr))
    del <- two; del[chr == "1" & pos > 1e6 & pos <= 1.2e6] <- 0            # homozygous, whole gene A
    loss <- two; loss[chr == "2"] <- 1                                     # one copy of chromosome 2
    part <- two; part[chr == "1" & pos > 1e6 & pos <= 1.05e6] <- 0         # a quarter of gene A
    edge <- two; edge[chr == "1" & pos > 1.2e6 & pos <= 1.23e6] <- 0       # only the last 30 kb of gene E (230 kb): less than a 50-kb piece
    edge[chr == "2" & pos > 1e6 & pos <= 1.03e6] <- 0                      # all of the short gene S (30 kb)
    cells <- data.table::data.table(pair = c("n1", "n2", "del", "loss", "part", "edge"), patient = "P", normal = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
                                    ploidy = c(2, 2, mean(del), mean(loss), mean(part), mean(edge)))
    cells$cov <- c(one("n1", two), one("n2", two), one("del", del), one("loss", loss), one("part", part), one("edge", edge))
    genes <- data.table::data.table(gene = c("A", "B", "DEAD", "E", "S"), chr = c("1", "2", "2", "1", "2"), start = c(1e6 + 1, 5e5 + 1, 1.52e6, 1e6 + 1, 1e6 + 1),
                                    end = c(1.2e6, 5.1e5, 1.56e6, 1.23e6, 1.03e6))
    d <- sc_gene_depth(cells, genes, cov_col = "cov")
    get <- function(p, g, k = "copies") d[pair == p & gene == g][[k]]
    expect_lt(get("del", "A"), 0.05)
    expect_equal(get("loss", "B"), 1, tolerance = 0.05)                    # one copy, although the foreground says 0.4
    expect_equal(get("n1", "B"), 2, tolerance = 0.05)
    expect_gt(get("part", "A"), 1); expect_lt(get("part", "A", "min_copies"), 0.05)
    expect_gt(get("edge", "E", "min_copies"), 0.5)                         # a cut-off piece at the edge does not count
    expect_lt(get("edge", "S", "min_copies"), 0.05); expect_gt(get("edge", "S"), 0.5)  # a short gene that is empty does
    expect_equal(get("loss", "DEAD", "usable_kb"), 0)
    expect_true(is.na(get("loss", "DEAD")))
})
