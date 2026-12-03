partial_reduction_object <- function() {
    cells <- paste0("cell", 1:6)
    counts <- matrix(1L, nrow = 2, ncol = 6,
                     dimnames = list(c("gene1", "gene2"), cells))
    object <- Seurat::CreateSeuratObject(Seurat::as.sparse(counts))
    object$perturbation <- c("control", "omitted", "treated",
                             "control", "treated", "omitted")

    embedded <- cells[c(1, 3, 4, 5)]
    scores <- cbind(PC_1 = c(0, 4, 2, 6), PC_2 = rep(0, 4))
    rownames(scores) <- embedded
    object[["pca"]] <- Seurat::CreateDimReducObject(
        embeddings = scores, key = "PC_", assay = "RNA"
    )
    object
}

test_that("edist uses labels for the cells in the selected reduction", {
    object <- partial_reduction_object()
    groups <- c("control", "treated")
    expected <- matrix(c(0, 6, 6, 0), nrow = 2, dimnames = list(groups, groups))
    expect_equal(as.matrix(edist(object, verbose = FALSE)), expected)
})

test_that("etest uses labels for the cells in the selected reduction", {
    object <- partial_reduction_object()
    reference <- subset(object, cells = rownames(Seurat::Embeddings(object, "pca")))
    set.seed(7)
    expected_test <- etest(reference, permutations = 19, verbose = FALSE)
    set.seed(7)
    expect_equal(etest(object, permutations = 19, verbose = FALSE), expected_test)
})

test_that("etest checks that the control group has cells in the reduction", {
    object <- partial_reduction_object()
    expect_error(etest(object, control = "omitted", verbose = FALSE),
                 "not found in the selected reduction")
})
