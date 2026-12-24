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

test_that("sc_gene_depth sees long empty stretches and pieces past the end of a gene", {
    dir <- tempfile("depth"); dir.create(dir)
    gr <- GenomicRanges::GRanges(rep("1", 4000), IRanges::IRanges(0:3999 * 1000 + 1, width = 1000)); pos <- GenomicRanges::start(gr)
    one <- function(name, from, to, base = 2) {
        cn <- rep(base, length(gr)); for (k in seq_along(from)) cn[pos > from[k] & pos <= to[k]] <- 0
        x <- gr; x$input.read.counts <- 100 * cn; f <- file.path(dir, paste0(name, ".rds")); saveRDS(x, f)
        data.table::data.table(pair = name, patient = "P", normal = grepl("^n", name), ploidy = mean(cn), cov = f)
    }
    ## gene G: 1.0-1.3 Mb
    cells <- rbind(one("n1", 0, 0), one("n2", 0, 0), one("long", 1.05e6, 1.2e6), one("short", 1.05e6, 1.125e6), one("past", 1.24e6, 1.4e6),
                   one("edge", 1.27e6, 1.5e6), one("edge1", 1.302e6, 1.5e6, 1), one("little", 1.294e6, 1.5e6, 1))
    d <- sc_gene_depth(cells, data.table::data.table(gene = "G", chr = "1", start = 1e6 + 1, end = 1.3e6), cov_col = "cov")
    data.table::setkey(d, pair)
    expect_lt(d["long"]$stretch_copies, 0.05)
    expect_lt(d["short"]$min_copies, 0.05); expect_true(is.na(d["short"]$stretch_copies))   # empty, but only 75 kb
    expect_lt(d["past"]$stretch_copies, 0.05)                              # 60 kb in the gene, 160 kb in all
    expect_gt(d["edge"]$min_copies, 0.5); expect_lt(d["edge"]$edge_copies, 0.05); expect_gt(d["edge"]$stretch_copies, 0.5)
    expect_gt(d["edge1"]$edge_copies, 0.5)                                 # one copy in the gene, the empty stretch is next to it
    expect_gt(d["little"]$edge_copies, 0.25)                               # 6 kb of the gene are not enough
    expect_true(is.na(d["n1"]$stretch_copies))
})
