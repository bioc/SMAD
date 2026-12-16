## Small hand-checkable data set: 4 runs, 4 preys.
##   r1: A B C    r2: A B    r3: C D    r4: A D
toy <- data.frame(
    idRun     = c("r1", "r1", "r1", "r2", "r2", "r3", "r3", "r4", "r4"),
    idBait    = c("A",  "A",  "A",  "A",  "A",  "C",  "C",  "A",  "A"),
    idPrey    = c("A",  "B",  "C",  "A",  "B",  "C",  "D",  "A",  "D"),
    countPrey = 1,
    lenPrey   = 1,
    stringsAsFactors = FALSE
)

## P(X >= k), X ~ Hypergeometric: n white, N - n black, m draws
upper_tail <- function(k, n, m, N) {
    sum(dhyper(k:min(n, m), n, N - n, m))
}

test_that("test data loads", {
    data("TestDatInput", package = "SMAD", envir = environment())
    expect_s3_class(TestDatInput, "data.frame")
    expect_equal(nrow(TestDatInput), 5000)
    expect_true(all(c("idRun", "idBait", "idPrey", "countPrey", "lenPrey")
                    %in% colnames(TestDatInput)))
})

test_that("all scoring functions reject malformed input", {
    for (fn in list(CompPASS, HG, Hart, DICE, PE)) {
        expect_error(fn(as.list(toy)), "data.frame")
        expect_error(fn(toy[, "countPrey", drop = FALSE]), "missing")
    }
})

test_that("Hart matches Hart et al. (2007) P(X >= k)", {
    res <- as.data.frame(Hart(toy))
    tn <- c(A = 3, B = 2, C = 2, D = 2)
    N <- sum(tn)
    pairs <- list(c("A", "B", 2), c("A", "C", 1), c("A", "D", 1),
                  c("B", "C", 1), c("C", "D", 1))
    expect_equal(nrow(res), length(pairs))
    for (p in pairs) {
        k <- as.integer(p[3])
        got <- res$Hart[res$InteractorA == p[1] & res$InteractorB == p[2]]
        expect_equal(got, -log(upper_tail(k, tn[[p[1]]], tn[[p[2]]], N)),
                     info = paste(p[1:2], collapse = "~"))
    }
})

test_that("Hart keeps pairs that always co-occur (regression)", {
    ## B is only ever seen together with A; such pairs used to get
    ## P(X > k) = 0, an infinite score, and were silently filtered out.
    res <- as.data.frame(Hart(toy))
    ab <- res[res$InteractorA == "A" & res$InteractorB == "B", ]
    expect_equal(nrow(ab), 1L)
    expect_true(is.finite(ab$Hart))
    expect_true(all(is.finite(res$Hart)))
})

test_that("HG matches the hypergeometric upper tail", {
    ## Equal NSAF within each run gives Tn = 1, so pair weights are
    ## co-occurrence counts and protein totals are summed pair weights.
    res <- as.data.frame(HG(toy))
    w <- c("A~B" = 2, "A~C" = 1, "A~D" = 1, "B~C" = 1, "C~D" = 1)
    deg <- c(A = 4, B = 3, C = 3, D = 2)
    N <- sum(w)
    expect_setequal(res$PPI, names(w))
    for (pp in names(w)) {
        ab <- strsplit(pp, "~")[[1]]
        got <- res$HG[res$PPI == pp]
        expect_equal(got,
                     -log(upper_tail(w[[pp]], deg[[ab[1]]], deg[[ab[2]]], N)),
                     info = pp)
    }
})

test_that("DICE is 2q / (2q + r + s)", {
    res <- DICE(toy)
    get_dice <- function(a, b) {
        res$DICE[res$InteractorA == a & res$InteractorB == b]
    }
    expect_type(res$DICE, "double")
    expect_equal(nrow(res), choose(4, 2))
    expect_equal(get_dice("A", "B"), 2 * 2 / (2 * 2 + 1 + 0))
    expect_equal(get_dice("A", "C"), 2 * 1 / (2 * 1 + 2 + 1))
    expect_equal(get_dice("B", "D"), 0)
    expect_true(all(res$DICE >= 0 & res$DICE <= 1))
})

test_that("CompPASS returns finite scores and a 98th-percentile WD scale", {
    data("TestDatInput", package = "SMAD", envir = environment())
    res <- CompPASS(TestDatInput)
    expect_s3_class(res, "data.frame")
    expect_true(all(c("idBait", "idPrey", "AvePSM", "scoreZ", "scoreS",
                      "scoreD", "Entropy", "scoreWD") %in% colnames(res)))
    expect_equal(nrow(res),
                 nrow(unique(TestDatInput[, c("idBait", "idPrey")])))
    expect_true(all(is.finite(res$scoreS)))
    expect_equal(unname(quantile(res$scoreWD, 0.98, na.rm = TRUE)), 1)
})

## Three baits; bait A has two replicate runs.
##   A (a1, a2): P1 = 4 and 2, P2 = 3 in a1 only
##   B (b1):     P1 = 1
##   C (c1):     P2 = 5, P3 = 2
cpToy <- data.frame(
    idRun     = c("a1", "a2", "a1", "b1", "c1", "c1"),
    idBait    = c("A",  "A",  "A",  "B",  "C",  "C"),
    idPrey    = c("P1", "P1", "P2", "P1", "P2", "P3"),
    countPrey = c(4, 2, 3, 1, 5, 2),
    stringsAsFactors = FALSE
)

test_that("CompPASS follows Sowa et al. (2009) and Behrends et al. (2010)", {
    res <- CompPASS(cpToy)
    expect_equal(nrow(res), 5L)
    k <- 3
    ## Stats table (average TSC per bait, 0 where not detected)
    X <- list(P1 = c(A = 3, B = 1, C = 0), P2 = c(A = 1.5, B = 0, C = 5),
              P3 = c(A = 0, B = 0, C = 2))
    nRep <- c(A = 2, B = 1, C = 1)
    seen <- list(A = c(P1 = 2, P2 = 1), B = c(P1 = 1), C = c(P2 = 1, P3 = 1))
    for (b in names(seen)) for (pr in names(seen[[b]])) {
        x <- X[[pr]]; xij <- x[[b]]; p <- seen[[b]][[pr]]
        f <- sum(x > 0); mu <- mean(x); sigma <- sd(x)
        row <- res[res$idBait == b & res$idPrey == pr, ]
        info <- paste(b, pr)
        expect_equal(row$AvePSM, xij, info = info)
        expect_equal(row$scoreZ, (xij - mu) / sigma, info = info)
        expect_equal(row$scoreS, sqrt(xij * k / f), info = info)
        expect_equal(row$scoreD, sqrt(xij * (k / f)^p), info = info)
    }
    ## WD before normalization, then scaled by its 98th percentile
    wdRaw <- function(b, pr) {
        x <- X[[pr]]
        sqrt(x[[b]] * ((k / sum(x > 0)) * (sd(x) / mean(x)))^seen[[b]][[pr]])
    }
    raw <- mapply(wdRaw, res$idBait, res$idPrey)
    expect_equal(res$scoreWD, unname(raw / quantile(raw, 0.98)))
})

test_that("CompPASS entropy uses a 0.5 pseudocount per run (BioPlex)", {
    res <- CompPASS(cpToy)
    H <- function(x) { q <- (x + 0.5) / sum(x + 0.5); -sum(q * log2(q)) }
    expect_equal(res$Entropy[res$idBait == "A" & res$idPrey == "P1"], H(c(4, 2)))
    ## Seen in one of two replicates: the missing run counts as 0
    expect_equal(res$Entropy[res$idBait == "A" & res$idPrey == "P2"], H(c(3, 0)))
    expect_equal(res$Entropy[res$idBait == "B"], 0)
})

test_that("CompPASS ignores zero rows and duplicate rows (regression)", {
    ## Used to count rows instead of runs, so explicit zeros and repeated
    ## rows changed AvePSM, the WD exponent p, and entropy.
    padded <- rbind(cpToy,
                    data.frame(idRun = c("a2", "b1", "a1"),
                               idBait = c("A", "B", "A"),
                               idPrey = c("P2", "P3", "P1"),
                               countPrey = c(0, 0, 1)))
    expect_equal(CompPASS(padded), CompPASS(cpToy))
})

test_that("CompPASS needs at least two baits", {
    expect_error(CompPASS(cpToy[cpToy$idBait == "A", ]), "two baits")
})

test_that("PE adds bait evidence from both directions (regression)", {
    ## A pulled down X; X was used as a bait and did not pull down A, so
    ## PE(A, X) = S_AX + S_XA with S_XA = log10(1 - r) (Collins et al., 2007).
    d <- data.frame(idRun  = c("r1", "r1", "r2", "r2", "r3"),
                    idBait = c("A",  "A",  "X",  "X",  "C"),
                    idPrey = c("X",  "Y",  "Z",  "W",  "Y"))
    r <- 0.37
    res <- as.data.frame(PE(d, rBait = r, cntPseudo = 1))
    ax <- res[res$PPI == "A~X", ]
    f <- (1 + 1) / (5 + 4 * 1)          # Eq. 9: X seen once, 5 obs, 4 preys
    p <- 1 - exp(-f * 2 * 1)            # Eq. 8: 2 preys in r1, A used once
    expect_equal(ax$spokeBP, log10((r + (1 - r) * p) / p))
    expect_equal(ax$spokePB, log10(1 - r))
    expect_equal(ax$PE, ax$spokeBP + log10(1 - r))
})

test_that("PE returns one finite score per candidate pair", {
    res <- PE(toy)
    expect_s3_class(res, "data.frame")
    expect_true(all(c("PPI", "InteractorA", "InteractorB", "PE")
                    %in% colnames(res)))
    expect_false(anyDuplicated(res$PPI) > 0)
    expect_true(all(is.finite(res$PE)))
    expect_true(all(res$InteractorA != res$InteractorB))
})

test_that(".pairs2 returns unordered combinations in lower.tri order", {
    p <- SMAD:::.pairs2(c("A", "B", "C", "D"))
    expect_equal(nrow(p), choose(4, 2))
    expect_equal(p[, 1], c("A", "A", "A", "B", "B", "C"))
    expect_equal(p[, 2], c("B", "C", "D", "C", "D", "D"))
    expect_equal(nrow(SMAD:::.pairs2("A")), 0L)
})

test_that("pair-based scores list each unordered pair once (regression)", {
    ## RcppAlgos 2.10.x with nThreads on character input returned ordered
    ## permutations, which duplicated pairs and mislabelled DICE/HG scores.
    data("TestDatInput", package = "SMAD", envir = environment())
    unordered <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "~")
    for (fn in c("HG", "Hart", "DICE", "PE")) {
        res <- as.data.frame(get(fn)(TestDatInput))
        key <- unordered(res$InteractorA, res$InteractorB)
        expect_false(anyDuplicated(key) > 0, info = fn)
        expect_true(all(res$InteractorA < res$InteractorB), info = fn)
    }
    nPrey <- length(unique(TestDatInput$idPrey))
    expect_equal(nrow(DICE(TestDatInput)), choose(nPrey, 2))
})
