# Map installed namespace declarations to authored help, including S4 dispatch.
# Usage: Rscript reference-inventory.R /path/to/antitrust output.csv
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
library(antitrust)
stopifnot(as.character(packageVersion("antitrust")) == "0.99.43.9000")
ns <- asNamespace("antitrust")
info <- parseNamespaceFile("antitrust", dirname(find.package("antitrust")))
pages <- list.files(file.path(args[1], "man"), pattern = "[.]Rd$", full.names = TRUE)
docs <- setNames(lapply(pages, tools::parse_Rd), basename(pages))
tag <- function(node) attr(node, "Rd_tag")
aliases <- lapply(docs, function(doc) {
  unlist(lapply(Filter(function(x) identical(tag(x), "\\alias"), doc), as.character),
         use.names = FALSE)
})
record <- function(kind, symbol, signature = "", alias = symbol, formals = NULL) {
  names <- names(aliases)[vapply(aliases, function(x) alias %in% x, logical(1))]
  # R's generic and graphical ANY fallback have their own external help.
  if (!length(names) && symbol %in% c("show", "summary", "plot"))
    names <- paste0(environmentName(environment(getGeneric(symbol))), "::", symbol)
  if (!length(names)) names <- "UNRESOLVED"
  doc <- docs[[names[1]]]
  sections <- vapply(doc, function(x) if (is.null(tag(x))) "" else tag(x), character(1))
  arguments <- if (is.null(formals)) "" else paste(deparse(formals, width.cutoff = 500),
                                                   collapse = " ")
  data.frame(kind, symbol, signature, lookup = alias, page = paste(names, collapse = " | "),
             formals = arguments, arguments_section = "\\arguments" %in% sections,
             value_section = "\\value" %in% sections, examples = "\\examples" %in% sections,
             seealso = "\\seealso" %in% sections)
}
rows <- lapply(info$exports, function(s) record("export", s, formals = formals(get(s, ns))))
for (s in info$exportClasses)
  rows[[length(rows) + 1L]] <- record("S4 class", s, alias = paste0(s, "-class"))
for (s in info$exportMethods) {
  rows[[length(rows) + 1L]] <- record("S4 generic", s, formals = formals(getGeneric(s)))
  methods <- findMethods(s, where = ns)
  for (signature in names(methods)) {
    method <- methods[[signature]]
    # S4 compiles differing method formals into .local inside the generic wrapper.
    expression <- as.list(body(method))
    local <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                      identical(x[[2L]], as.name(".local")) &&
                      is.call(x[[3L]]) && identical(x[[3L]][[1L]], as.name("function")),
                    expression)
    actual <- if (length(local)) local[[1L]][[3L]][[2L]] else formals(method)
    rows[[length(rows) + 1L]] <- record("S4 method", s, signature,
                                        paste0(s, ",", signature, "-method"), actual)
  }
}
for (i in seq_len(nrow(info$S3methods))) {
  method <- info$S3methods[i, ]
  name <- paste(method[1:2], collapse = ".")
  rows[[length(rows) + 1L]] <- record("S3 registration", method[1], method[2],
                                      alias = name, formals = formals(get(name, ns)))
}
inventory <- do.call(rbind, rows)
write.csv(inventory, args[2], row.names = FALSE)
print(table(inventory$kind))
print(inventory[inventory$page == "UNRESOLVED", c("kind", "symbol", "signature")])
cat(length(docs), "pages;", length(unique(unlist(aliases))), "unique aliases\n")
stopifnot(!any(inventory$page == "UNRESOLVED"))
