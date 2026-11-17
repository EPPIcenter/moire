# Does a fit hold candidates for nested kin? The model has one level of
# kinship: a related group's clones are recombinants of two parents, and a
# clone can be a partial member at a lower descent share. It cannot say
# that a member of sibship A and an outsider are the parents of sibship B.
# Such a B would be fitted as a group of its own, or as partial members of
# A. This looks for the trace that would leave in the founders, to
# interpret: real data have no truth, so read the scores against the same
# script's output on simulated fits with no nested kin planted.
#
# The trace. If clone c is a parent of group G, c's founder is one of G's
# two parents' alleles at every locus, so it is among the alleles G's
# members' founders show wherever both parents' alleles are seen. If B's
# parent is an offspring of A's parents, one of B's two parental alleles
# is among A's at every locus. So, at STEPS recorded steps of each chain:
#
# - group and clone: for each group G with MIN_MEMBERS or more member
#   clones (clones at the member descent share) and each clone c that is
#   not a member of G, the number of loci at which c's founder is among
#   the alleles G's members' founders show. By chance that is a sum over
#   loci of Bernoulli draws, each with the frequency of G's alleles in the
#   fitted allele tables of the sites c's carriers were sampled at (their
#   populations, without known sites), weighted by carriers. Not the table
#   at c's group's origin: a partial member of G has G's origin, and where
#   G's carriers are most of a site's samples that table leans to G's own
#   alleles. `z` is the count less its chance mean over its chance sd,
#   `nlp` is -log10 of the exact chance of a count as large, `by_chance`
#   the exact chance of a z of Z_MIN or more, and `llr_parent` the log
#   likelihood ratio of "a parent or a member of G" (its allele is seen
#   unless no member took it, or a mismatch at MISMATCH) against chance.
# - group and group: for a reference group A (MIN_MEMBERS or more members)
#   and a query group B (2 or more), the distinct alleles B's members'
#   founders show at each locus that are among A's, against the same
#   chance for each distinct allele at B's carriers' sites. Distinct
#   alleles, not members, because B's members repeat their two parents'
#   alleles. Both directions are scored when both groups are large
#   enough. The expectation is the same in both (two allele pairs with
#   one in common), so direction shows only through a clone: one clone of
#   A that sits wholly within B's alleles.
# - clones near one group: a second sibship whose parent is a member of G
#   may be fitted as partial members of G. Then its clones share their
#   other parent too. For each pair of clones that are partial members of
#   G at a step, or score a z of NEAR_Z or more against it, the loci at
#   which both founders are outside G's alleles, and at how many of those
#   the two are identical, against the chance of that from their sites'
#   tables less G's alleles. Siblings by a parent outside G are identical
#   at nearly all such loci (and so is one clone held as two, which is
#   identical at the other loci as well); two separate relatives of G at
#   the chance rate.
#
# A member of G that the fit placed elsewhere scores as a parent does, and
# so does a clone that is a copy of a member. The table says what else is
# known: `mates_z` is the mean z of the other clones of c's own group
# against G (as high as c's when c's group and G are one sibship in two
# pieces; about half when c alone is the link), `coi` the mean strain
# count of c's carriers (a clone carried once by a host of many strains
# has founders the data barely hold, and those of a partial member are
# drawn towards G's alleles by the fit itself), `shared_hosts` whether c's
# carriers also carry clones of G (then c's founders were drawn from
# barcodes that hold G's alleles, and the pair is left out of the counts),
# and `linked_member`, `linked_partial` and `linked_share` whether the fit
# already links them: the share of c's (or B's) carriers that carry a
# member, or a partial member, of G (or A) over the steps at which G is
# present, and those partial members' mean descent share.
#
# Clone and group numbers change between steps. A clone is known by its
# carriers and a group by its member clones' carriers; sets that overlap
# by more than half (Jaccard) are one clone or group, named by the set
# seen at the most steps. Where two clones at a step are one such clone
# the larger z is kept. A pair counts as a candidate when it is scored at
# MIN_PRESENT of the sampled steps or more, in two chains or more, with no
# shared host at most of them, and its mean z over those steps is Z_MIN or
# more.
#
#   Rscript data-raw/nested_kin/candidate_parents.R <lib> <fit.rds> <out.rds>
#
# <fit.rds> is a fit, or a list with `$fit` (known_sites_fit.R's, with
# `$sites` and `$region` naming the sites). If the fit's data carry a
# simulation's planted kin (`kin_set`, or `pair` and `role`), each pair is
# marked with the planted sets of its carriers. STEPS (default 20),
# MIN_MEMBERS (3), MIN_PRESENT (0.25), Z_MIN (4), NEAR_Z (3), MISMATCH
# (0.05) and TOP (20, the rows printed) in the environment. <out.rds>
# holds the three tables (`clones`, `groups`, `near`), the groups and
# clones they name, and the settings. One core.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
x <- readRDS(a[2])
out_path <- a[3]
fit <- if (inherits(x, "moire_fit")) x else x$fit
env_num <- function(name, default) as.numeric(Sys.getenv(name, default))
n_steps <- as.integer(env_num("STEPS", "20"))
min_members <- as.integer(env_num("MIN_MEMBERS", "3"))
min_present <- env_num("MIN_PRESENT", "0.25")
z_min <- env_num("Z_MIN", "4")
near_z <- env_num("NEAR_Z", "3")
mismatch <- env_num("MISMATCH", "0.05")
top <- as.integer(env_num("TOP", "20"))

model <- fit$model
stopifnot(isTRUE(model$clone_families))
dat <- fit$args$data
n <- length(dat$sample_ids)
n_loci <- length(dat$loci)
has_share <- isTRUE(model$descent_share)
free_origin <- isTRUE(model$free_origin)
parent_mismatch <- fit$sampler_args$parent_mismatch_rate
member_share <- 1 - if (is.null(parent_mismatch)) 0 else parent_mismatch

# What is known of each sample: its site, and a simulation's planted kin.
site <- rep(NA_character_, n)
known_site <- NULL
if (isTRUE(model$fixed_labels)) {
  known_site <- as.integer(fit$sampler_args$population_labels)
  names_k <- if (!is.null(x$sites)) x$sites else fit$sampler_args$sites
  site <- as.character(names_k[known_site])
  if (!is.null(x$region)) {
    long <- as.data.frame(moire::namibia_data)
    district <- long$HealthDistrict[match(dat$sample_ids, long$sample_id)]
    if (length(unique(district)) > 1L) site <- paste(district, site, sep = "/")
  }
}
planted <- NULL
if (!is.null(dat$kin_set)) {
  planted <- list(set = dat$kin_set, role = rep("", n))
} else if (!is.null(dat$pair)) {
  planted <- list(set = dat$pair, role = dat$role)
}

# The chance law of a count: over loci, `size[l, c]` draws each a hit at
# chance `p[l, c]` (one row per locus, one column per clone or group).
# Row c of the result holds the chance of k or more hits, k from 0.
count_law <- function(size, p) {
  d <- matrix(0, ncol(p), max(colSums(size)) + 1L)
  d[, 1] <- 1
  for (l in seq_len(nrow(p))) {
    nd <- d * stats::dbinom(0, size[l, ], p[l, ])
    for (j in seq_len(max(size[l, ]))) {
      to <- (j + 1L):ncol(d)
      nd[, to] <- nd[, to] + d[, to - j, drop = FALSE] * stats::dbinom(j, size[l, ], p[l, ])
    }
    d <- nd
  }
  d <- d[, ncol(d):1, drop = FALSE]
  for (k in seq_len(ncol(d))[-1]) d[, k] <- d[, k] + d[, k - 1L]
  d[, ncol(d):1, drop = FALSE]
}
at_least <- function(law, count) {
  at <- pmin(pmax(count, 0), ncol(law) - 1L) + 1L
  ifelse(count < ncol(law), law[cbind(seq_along(count), at)], 0)
}
key_of <- function(v) paste(sort(unique(v)), collapse = ",")

# One step's scores: a row per (group, clone) and per (reference, query).
step_scores <- function(ch, r, t) {
  held <- lapply(ch$carried_clones, `[[`, t)
  host <- rep.int(seq_len(n), lengths(held))
  clone <- unlist(held)
  founders <- ch$clone_founders[[t]]
  n_clones <- ncol(founders)
  family <- ch$clone_family[[t]]
  if (!length(clone) || !n_clones) return(NULL)
  carriers <- split(host, factor(clone, levels = seq_len(n_clones)))
  clone_key <- vapply(carriers, key_of, "")
  share <- if (has_share) ch$clone_descent_share[[t]] else rep(member_share, n_clones)
  member <- share >= member_share - 1e-8
  origin <- if (free_origin) ch$clone_origin[[t]] else rep(NA_integer_, n_clones)
  strains <- vapply(ch$coi, `[`, 1L, t)
  if (!is.null(ch$co_transmitting)) strains <- strains + vapply(ch$co_transmitting, `[`, 1L, t)
  # Each clone's carriers' sites, as weights over the sites with a clone.
  at <- if (is.null(known_site)) vapply(ch$population_labels, `[`, 1L, t) else known_site
  sites <- sort(unique(at[host]))
  site_weight <- function(hosts) {
    w <- tabulate(match(at[hosts], sites), length(sites))
    w / sum(w)
  }
  weight <- vapply(carriers, site_weight, numeric(length(sites)))
  dim(weight) <- c(length(sites), n_clones)
  tables <- lapply(sites, function(k) lapply(ch$allele_freqs[[k]], `[[`, t))

  groups <- as.integer(names(which(table(family[member]) >= 2L)))
  if (!length(groups)) return(NULL)
  members <- lapply(groups, function(g) which(family == g & member))
  group_key <- vapply(members, function(m) key_of(unlist(carriers[m])), "")
  group_origin <- vapply(members, function(m) origin[m[1]], 1L)
  group_weight <- vapply(members, function(m) site_weight(unique(unlist(carriers[m]))),
                         numeric(length(sites)))
  dim(group_weight) <- c(length(sites), length(groups))
  # shown[[l]][allele, group]: the group's members' founders show the allele.
  shown <- lapply(seq_len(n_loci), function(l) {
    m <- matrix(FALSE, length(tables[[1]][[l]]), length(groups))
    for (j in seq_along(groups)) m[founders[l, members[[j]]], j] <- TRUE
    m
  })
  distinct <- t(vapply(shown, colSums, numeric(length(groups))))
  if (length(groups) == 1L) distinct <- matrix(distinct, ncol = 1L)
  clone_rows <- list()
  group_rows <- list()
  near_rows <- list()
  links <- list()
  for (j in which(lengths(members) >= min_members)) {
    g <- groups[j]
    hit <- matrix(FALSE, n_loci, n_clones)
    at_site <- matrix(0, n_loci, length(sites))
    among <- matrix(0, n_loci, length(groups))
    for (l in seq_len(n_loci)) {
      s <- shown[[l]][, j]
      hit[l, ] <- s[founders[l, ]]
      for (k in seq_along(sites)) at_site[l, k] <- sum(tables[[k]][[l]][s])
      among[l, ] <- colSums(shown[[l]][s, , drop = FALSE])
    }
    at_site <- pmin(pmax(at_site, 1e-6), 1 - 1e-6)
    in_g <- family == g
    # How many of G's clones each sample carries.
    carries_g <- tabulate(host[in_g[clone]], n)
    # Clones that are not members of G.
    p <- at_site %*% weight
    count <- colSums(hit)
    mean_c <- colSums(p)
    sd_c <- sqrt(colSums(p * (1 - p)))
    z <- (count - mean_c) / sd_c
    law <- count_law(matrix(1L, n_loci, n_clones), p)
    seen <- 1 - 0.5^length(members[[j]]) * (1 - p)
    q <- (1 - mismatch) * seen + mismatch * p
    llr <- colSums(hit * log(q / p) + (!hit) * log((1 - q) / (1 - p)))
    outside <- which(!(in_g & member))
    family_sum <- tapply(z[!in_g], family[!in_g], sum)
    family_n <- tapply(z[!in_g], family[!in_g], length)
    f <- as.character(family)
    mates <- ifelse(in_g, NA, (family_sum[f] - z) / (family_n[f] - 1))
    mates[!is.finite(mates)] <- NA
    clone_rows[[length(clone_rows) + 1L]] <- data.frame(
      chain = r, step = t, group = group_key[j], clone = clone_key[outside],
      hits = count[outside], chance = mean_c[outside], z = z[outside],
      nlp = -log10(pmax(at_least(law, count), 1e-300))[outside],
      by_chance = at_least(law, ceiling(mean_c + z_min * sd_c - 1e-9))[outside],
      llr_parent = llr[outside],
      partial = in_g[outside], share = ifelse(in_g[outside], share[outside], NA),
      shared_hosts = vapply(outside, function(c) sum(carries_g[carriers[[c]]] > in_g[c]), 0),
      own_group = as.vector(table(family)[f])[outside], mates_z = mates[outside],
      coi = vapply(carriers[outside], function(h) mean(strains[h]), 0),
      members = length(members[[j]]), origin = origin[outside],
      group_origin = group_origin[j], stringsAsFactors = FALSE
    )
    # Pairs of clones near G: alike where both are outside G's alleles?
    near <- which(!(in_g & member) & (in_g | z >= near_z))
    if (length(near) >= 2L) {
      beyond <- lapply(near, function(c) lapply(seq_len(n_loci), function(l) {
        f <- Reduce(`+`, Map(function(tb, w) tb[[l]] * w, tables, weight[, c]))
        f[shown[[l]][, j]] <- 0
        f / sum(f)
      }))
      for (i in utils::combn(length(near), 2, simplify = FALSE)) {
        c1 <- near[i[1]]
        c2 <- near[i[2]]
        both <- which(!hit[, c1] & !hit[, c2])
        q <- vapply(both, function(l) sum(beyond[[i[1]]][[l]] * beyond[[i[2]]][[l]]), 0)
        near_rows[[length(near_rows) + 1L]] <- data.frame(
          chain = r, step = t, group = group_key[j], clone_1 = clone_key[c1],
          clone_2 = clone_key[c2], both = length(both),
          same = sum(founders[both, c1] == founders[both, c2]), chance = sum(q),
          variance = sum(q * (1 - q)), identical = mean(founders[, c1] == founders[, c2]),
          one_group = family[c1] == family[c2], partial_1 = in_g[c1], partial_2 = in_g[c2],
          shared_hosts = length(intersect(carriers[[c1]], carriers[[c2]])),
          stringsAsFactors = FALSE
        )
      }
    }
    # Query groups against G's alleles, one chance per distinct allele.
    others <- setdiff(seq_along(groups), j)
    if (length(others)) {
      pb <- at_site %*% group_weight[, others, drop = FALSE]
      size <- distinct[, others, drop = FALSE]
      found <- colSums(among[, others, drop = FALSE])
      sd_b <- sqrt(colSums(size * pb * (1 - pb)))
      zb <- (found - colSums(size * pb)) / sd_b
      law <- count_law(size, pb)
      member_share_in <- vapply(others, function(o) mean(hit[, members[[o]]]), 0)
      group_rows[[length(group_rows) + 1L]] <- data.frame(
        chain = r, step = t, reference = group_key[j], query = group_key[others],
        found = found, distinct = colSums(size), chance = colSums(size * pb),
        z = zb, nlp = -log10(pmax(at_least(law, found), 1e-300)),
        by_chance = at_least(law, ceiling(colSums(size * pb) + z_min * sd_b - 1e-9)),
        member_hits = member_share_in, member_chance = colMeans(pb),
        shared_hosts = vapply(others, function(o) {
          sum(carries_g[unique(unlist(carriers[family == groups[o]]))] > 0)
        }, 0),
        members = length(members[[j]]), query_members = lengths(members[others]),
        origin = group_origin[others], group_origin = group_origin[j],
        stringsAsFactors = FALSE
      )
    }
    # Who carries a member, or a partial member, of G, and at what share.
    partial_share <- rep(NA_real_, n)
    for (c in which(in_g & !member)) partial_share[carriers[[c]]] <- share[c]
    carries_member <- logical(n)
    carries_member[unlist(carriers[members[[j]]])] <- TRUE
    links[[length(links) + 1L]] <- list(group = group_key[j], member = carries_member,
                                        partial = partial_share)
  }
  list(clones = do.call(rbind, clone_rows), groups = do.call(rbind, group_rows),
       near = do.call(rbind, near_rows), links = links, group_keys = group_key,
       clone_keys = unique(clone_key), n_groups = sum(lengths(members) >= min_members),
       n_clones = n_clones)
}

scored <- list()
for (r in seq_along(fit$chains)) {
  ch <- fit$chains[[r]]
  recorded <- length(ch$clone_family)
  for (t in unique(round(seq(recorded / n_steps, recorded, length.out = n_steps)))) {
    scored[[length(scored) + 1L]] <- step_scores(ch, r, t)
  }
}
total_steps <- length(scored)
scored <- scored[!vapply(scored, is.null, NA)]
clone_rows <- do.call(rbind, lapply(scored, `[[`, "clones"))
group_rows <- do.call(rbind, lapply(scored, `[[`, "groups"))
near_rows <- do.call(rbind, lapply(scored, `[[`, "near"))
links <- unlist(lapply(scored, `[[`, "links"), recursive = FALSE)
if (is.null(clone_rows)) stop("no group of ", min_members, " member clones at any sampled step")

# One name for the sets that are one clone, or one group, across steps:
# each set joins the most often seen set it overlaps by more than half.
same_across_steps <- function(keys) {
  seen <- sort(table(keys), decreasing = TRUE)
  sets <- lapply(strsplit(names(seen), ","), as.integer)
  size <- lengths(sets)
  name <- seq_along(sets)
  kept <- integer(0)
  holds <- vector("list", n)
  for (i in seq_along(sets)) {
    s <- sets[[i]]
    best <- 0
    if (size[i] > 1L) {
      for (k in unique(unlist(holds[s]))) {
        both <- sum(s %in% sets[[k]])
        j <- both / (size[i] + size[k] - both)
        if (j > 0.5 && j > best) {
          best <- j
          name[i] <- k
        }
      }
    }
    if (best == 0) {
      kept <- c(kept, i)
      for (h in s) holds[[h]] <- c(holds[[h]], i)
    }
  }
  list(name = stats::setNames(names(seen)[name], names(seen)),
       sets = stats::setNames(sets[kept], names(seen)[kept]))
}
group_names <- same_across_steps(unlist(lapply(scored, `[[`, "group_keys")))
clone_names <- same_across_steps(unlist(lapply(scored, `[[`, "clone_keys")))
clone_rows$group <- unname(group_names$name[clone_rows$group])
clone_rows$clone <- unname(clone_names$name[clone_rows$clone])
if (!is.null(group_rows)) {
  group_rows$reference <- unname(group_names$name[group_rows$reference])
  group_rows$query <- unname(group_names$name[group_rows$query])
  # Two groups at a step that are one group by name (they share hosts).
  group_rows <- group_rows[group_rows$reference != group_rows$query, ]
}

describe_sites <- function(set) {
  if (all(is.na(site[set]))) return("")
  tab <- sort(table(site[set]), decreasing = TRUE)
  paste(sprintf("%s %d", names(tab), as.vector(tab)), collapse = ", ")
}
# The planted set most of a set's samples are of, "" for none.
planted_of <- function(set) {
  if (is.null(planted)) return("")
  label <- ifelse(is.na(planted$set[set]), "", paste0(planted$set[set], planted$role[set]))
  tab <- table(label)
  best <- names(tab)[which.max(tab)]
  if (max(tab) > length(set) / 2) best else ""
}
planted_relation <- function(a, b) {
  if (is.null(planted)) return(rep(NA_character_, length(a)))
  set <- function(v) sub("[A-Za-z]+$", "", v)
  ifelse(a == "" | b == "", "not both planted",
         ifelse(a == b, "one planted set",
                ifelse(set(a) == set(b), "planted relatives", "two planted sets")))
}

most_often <- function(v) {
  if (all(is.na(v))) NA_integer_ else as.integer(names(which.max(table(v))))
}
# A pair's rows over steps into one row: how often it is scored, its mean
# scores, each chain's mean z, and how far the fit links the two already.
summarize_pairs <- function(rows, left, right, right_sets, extra) {
  rows <- rows[order(-rows$z), ]
  rows <- rows[!duplicated(rows[, c("chain", "step", left, right)]), ]
  pair <- paste(rows[[left]], rows[[right]], sep = " | ")
  first <- !duplicated(pair)
  id <- match(pair, pair[first])
  steps <- as.vector(table(id))
  avg <- function(v) as.vector(tapply(v, id, mean, na.rm = TRUE))
  chains <- sort(unique(rows$chain))
  by_chain <- tapply(rows$z, list(id, factor(rows$chain, chains)), mean)
  out <- data.frame(
    left = rows[[left]][first], right = rows[[right]][first],
    present = steps / total_steps, chains = rowSums(!is.na(by_chain)),
    z = avg(rows$z), z_sd = as.vector(tapply(rows$z, id, stats::sd)),
    z_chains = apply(by_chain, 1, function(v) paste(ifelse(is.na(v), "-", sprintf("%.1f", v)), collapse = "/")),
    z_chain_min = apply(by_chain, 1, min, na.rm = TRUE),
    nlp = avg(rows$nlp), by_chance = avg(rows$by_chance), members = avg(rows$members),
    shared_hosts = avg(rows$shared_hosts > 0),
    origin = as.vector(tapply(rows$origin, id, most_often)),
    group_origin = as.vector(tapply(rows$group_origin, id, most_often)),
    stringsAsFactors = FALSE
  )
  for (nm in extra) out[[nm]] <- avg(rows[[nm]])
  # Linked already: the right side's carriers that carry a member, or a
  # partial member, of the left group, over the steps the group is at.
  left_sets <- group_names$sets[out$left]
  sets <- right_sets[out$right]
  out$carriers <- lengths(sets)
  out$group_carriers <- lengths(left_sets)
  member <- partial <- share <- at <- numeric(nrow(out))
  link_group <- unname(group_names$name[vapply(links, `[[`, "", "group")])
  for (i in seq_along(links)) {
    rows_i <- which(out$left == link_group[i])
    if (!length(rows_i)) next
    lk <- links[[i]]
    for (k in rows_i) {
      s <- sets[[k]]
      member[k] <- member[k] + mean(lk$member[s])
      part <- lk$partial[s]
      partial[k] <- partial[k] + mean(!is.na(part) & !lk$member[s])
      if (any(!is.na(part))) {
        share[k] <- share[k] + mean(part, na.rm = TRUE)
        at[k] <- at[k] + 1
      }
    }
  }
  n_at <- as.vector(table(link_group)[out$left])
  out$group_present <- n_at / total_steps
  out$linked_member <- member / n_at
  out$linked_partial <- partial / n_at
  out$linked_share <- ifelse(at > 0, share / at, NA)
  out$sites <- vapply(sets, describe_sites, "")
  out$group_sites <- vapply(left_sets, describe_sites, "")
  out$samples <- vapply(sets, function(s) paste(dat$sample_ids[s], collapse = ","), "")
  out$group_samples <- vapply(left_sets, function(s) paste(dat$sample_ids[s], collapse = ","), "")
  out$planted <- vapply(sets, planted_of, "")
  out$group_planted <- vapply(left_sets, planted_of, "")
  out$relation <- planted_relation(out$group_planted, out$planted)
  out$scored <- out$present >= min_present & out$chains >= 2L & out$shared_hosts < 0.5
  out$candidate <- out$scored & out$z >= z_min
  out[order(-out$candidate, -out$scored, -out$z), ]
}
clones <- summarize_pairs(clone_rows, "group", "clone", clone_names$sets,
                          c("hits", "chance", "llr_parent", "partial", "share", "own_group", "mates_z", "coi"))
names(clones)[1:2] <- c("group", "clone")
groups <- NULL
if (!is.null(group_rows)) {
  groups <- summarize_pairs(group_rows, "reference", "query", group_names$sets,
                            c("found", "distinct", "chance", "member_hits", "member_chance", "query_members"))
  names(groups)[1:2] <- c("reference", "query")
  # The other direction's z, where the query is large enough to be a reference.
  back <- match(paste(groups$query, groups$reference), paste(groups$reference, groups$query))
  groups$z_back <- groups$z[back]
}

# Pairs of clones near one group, over steps: how alike the two are where
# both are outside the group's alleles.
near <- NULL
if (!is.null(near_rows)) {
  near_rows$group <- unname(group_names$name[near_rows$group])
  c1 <- unname(clone_names$name[near_rows$clone_1])
  c2 <- unname(clone_names$name[near_rows$clone_2])
  swap <- c1 > c2
  near_rows$clone_1 <- ifelse(swap, c2, c1)
  near_rows$clone_2 <- ifelse(swap, c1, c2)
  partial_1 <- near_rows$partial_1
  near_rows$partial_1 <- ifelse(swap, near_rows$partial_2, partial_1)
  near_rows$partial_2 <- ifelse(swap, partial_1, near_rows$partial_2)
  near_rows <- near_rows[!duplicated(near_rows[, c("chain", "step", "group", "clone_1", "clone_2")]), ]
  pair <- paste(near_rows$group, near_rows$clone_1, near_rows$clone_2, sep = " | ")
  first <- !duplicated(pair)
  id <- match(pair, pair[first])
  total <- function(v) as.vector(tapply(v, id, sum))
  avg <- function(v) as.vector(tapply(v, id, mean))
  near <- data.frame(
    group = near_rows$group[first], clone_1 = near_rows$clone_1[first],
    clone_2 = near_rows$clone_2[first], present = as.vector(table(id)) / total_steps,
    chains = as.vector(tapply(near_rows$chain, id, function(v) length(unique(v)))),
    both = avg(near_rows$both), same = total(near_rows$same) / total(near_rows$both),
    chance = total(near_rows$chance) / total(near_rows$both),
    z = avg(ifelse(near_rows$variance > 0,
                   (near_rows$same - near_rows$chance) / sqrt(near_rows$variance), NA)),
    identical = avg(near_rows$identical), one_group = avg(near_rows$one_group),
    partial_1 = avg(near_rows$partial_1), partial_2 = avg(near_rows$partial_2),
    shared_hosts = avg(near_rows$shared_hosts > 0), stringsAsFactors = FALSE
  )
  for (k in 1:2) {
    sets <- clone_names$sets[near[[paste0("clone_", k)]]]
    near[[paste0("carriers_", k)]] <- lengths(sets)
    near[[paste0("sites_", k)]] <- vapply(sets, describe_sites, "")
    near[[paste0("samples_", k)]] <- vapply(sets, function(s) paste(dat$sample_ids[s], collapse = ","), "")
    near[[paste0("planted_", k)]] <- vapply(sets, planted_of, "")
  }
  near$group_sites <- vapply(group_names$sets[near$group], describe_sites, "")
  near$group_samples <- vapply(group_names$sets[near$group],
                               function(s) paste(dat$sample_ids[s], collapse = ","), "")
  near <- near[order(-near$z), ]
}

# Report.
short <- function(v, width = 34) ifelse(nchar(v) > width, paste0(substr(v, 1, width - 2), ".."), v)
cat(sprintf("%s: %d samples, %d loci, %d chains, %d steps read\n", basename(a[2]), n, n_loci,
            length(fit$chains), total_steps))
cat(sprintf("Per step: %.1f groups of %d or more member clones, %.0f clones\n",
            sum(vapply(scored, `[[`, 0, "n_groups")) / total_steps, min_members,
            mean(vapply(scored, `[[`, 0, "n_clones"))))
is_linked <- function(tab) {
  at_scored <- if (is.null(tab$partial)) 0 else tab$partial
  pmax(at_scored, tab$linked_member + tab$linked_partial) >= 0.5
}
null_line <- function(tab, label) {
  s <- tab[tab$scored, ]
  if (!nrow(s)) {
    cat(sprintf("\n%s: none scored at %.2f of the steps in two chains\n", label, min_present))
    return(invisible())
  }
  cat(sprintf("\n%s: %d pairs scored (at %.2f of the steps or more, two chains, no shared host); %d more with a shared host\n",
              label, nrow(s), min_present,
              sum(tab$present >= min_present & tab$chains >= 2L & tab$shared_hosts >= 0.5)))
  cat(sprintf("  mean z over a pair's steps: mean %.2f, sd %.2f; quantiles 50%% %.2f, 90%% %.2f, 99%% %.2f, 99.9%% %.2f, max %.2f\n",
              mean(s$z), stats::sd(s$z), stats::quantile(s$z, 0.5), stats::quantile(s$z, 0.9),
              stats::quantile(s$z, 0.99), stats::quantile(s$z, 0.999), max(s$z)))
  cat(sprintf("  z of %.1f or more: %d (the fitted tables' chance law gives %.3f of %d); z of 3 or more: %d (a standard normal gives %.1f)\n",
              z_min, sum(s$candidate), sum(s$by_chance), nrow(s),
              sum(s$z >= 3), nrow(s) * stats::pnorm(-3)))
  cand <- s[s$candidate, ]
  if (nrow(cand)) {
    linked <- is_linked(cand)
    cat(sprintf("  of the %d: %d the fit links already (a partial member of the group at half the scored steps or more, or half its carriers or more carry a member or partial member of it), %d it does not\n",
                nrow(cand), sum(linked), sum(!linked)))
    cat(sprintf("  in every chain that scored them at z of %.1f or more: %d\n", z_min,
                sum(cand$z_chain_min >= z_min)))
    if (!is.null(planted)) {
      cat("  by what was planted:\n")
      print(table(relation = cand$relation, linked = ifelse(linked, "linked", "not linked")))
    }
  }
  if (!is.null(planted)) {
    cat("  mean z by what was planted (scored pairs):\n")
    print(stats::aggregate(cbind(pairs = 1, z = s$z) ~ relation, s, function(v) if (all(v == 1)) length(v) else round(mean(v), 2)),
          row.names = FALSE)
    cat(sprintf("  largest z of a pair not of one planted set or planted relatives: %.2f\n",
                max(c(-Inf, s$z[!s$relation %in% c("one planted set", "planted relatives")]))))
  }
}
null_line(clones, "Group and clone")
top_rows <- function(tab) {
  tab <- tab[tab$present >= min_present / 2 & tab$chains >= 2L, ]
  utils::head(tab[order(-tab$z), ], top)
}
show <- top_rows(clones)
if (nrow(show)) {
  cat(sprintf("\nTop %d by z (group | clone), among pairs at %.3f of the steps or more in two chains, shared hosts included:\n",
              nrow(show), min_present / 2))
  print(data.frame(
    z = round(show$z, 1), chains = show$z_chains, nlp = round(show$nlp, 1),
    within = sprintf("%.2f/%.2f", show$hits / n_loci, show$chance / n_loci),
    present = round(show$present, 2), partial = round(show$partial, 2),
    members = round(show$members, 1),
    g_hosts = show$group_carriers, c_hosts = show$carriers, coi = round(show$coi, 1),
    own = round(show$own_group, 1),
    mates_z = ifelse(is.na(show$mates_z), "-", sprintf("%.1f", show$mates_z)),
    host = round(show$shared_hosts, 2),
    linked = sprintf("%.2f+%.2f@%s", show$linked_member, show$linked_partial,
                     ifelse(is.na(show$linked_share), "-", sprintf("%.2f", show$linked_share))),
    cand = ifelse(show$candidate, "yes", ""),
    planted = if (is.null(planted)) "" else paste(show$group_planted, show$planted, sep = "|"),
    group_sites = short(show$group_sites), clone_sites = short(show$sites)
  ), row.names = FALSE, right = FALSE)
  cat("within: share of loci at which the clone's founder is among the group's alleles / by chance.\n",
      "present: share of the steps read at which the pair is scored; partial: share of those at which the clone is a partial member of the group.\n",
      "linked: share of the clone's carriers carrying a member + a partial member of the group @ its descent share.\n",
      "own: clones in the clone's own group; mates_z: their mean z against the group; host: steps with a shared host.\n",
      "coi: the mean strain count of the clone's carriers. A clone carried once by a host of many strains has founders the data\n",
      "  barely hold, and as a partial member they are drawn towards the group's alleles: its z is then not evidence apart from the link.\n", sep = "")
}
if (!is.null(groups)) {
  null_line(groups, "Group and group (query's distinct alleles among the reference's)")
  show <- top_rows(groups)
  if (nrow(show)) {
    cat(sprintf("\nTop %d by z (reference | query), on the same terms:\n", nrow(show)))
    print(data.frame(
      z = round(show$z, 1), chains = show$z_chains,
      back = ifelse(is.na(show$z_back), "-", sprintf("%.1f", show$z_back)),
      alleles = sprintf("%.2f/%.2f", show$found / show$distinct, show$chance / show$distinct),
      members_in = sprintf("%.2f/%.2f", show$member_hits, show$member_chance),
      present = round(show$present, 2), ref_members = round(show$members, 1),
      q_members = round(show$query_members, 1), ref_hosts = show$group_carriers,
      q_hosts = show$carriers, host = round(show$shared_hosts, 2),
      linked = sprintf("%.2f+%.2f@%s", show$linked_member, show$linked_partial,
                       ifelse(is.na(show$linked_share), "-", sprintf("%.2f", show$linked_share))),
      cand = ifelse(show$candidate, "yes", ""),
      planted = if (is.null(planted)) "" else paste(show$group_planted, show$planted, sep = "|"),
      ref_sites = short(show$group_sites), query_sites = short(show$sites)
    ), row.names = FALSE, right = FALSE)
    cat("alleles: share of the query's distinct alleles among the reference's / by chance; members_in: the same per member clone.\n",
        "back: the z with the two exchanged, where the query has ", min_members, " members.\n", sep = "")
  }
}
if (!is.null(near)) {
  show <- utils::head(near[near$present >= min_present / 2 & near$chains >= 2L, ], top)
  cat(sprintf("\nClones near one group (partial members of it, or a z of %.1f or more against it): %d pairs at %.3f of the steps or more in two chains\n",
              near_z, sum(near$present >= min_present / 2 & near$chains >= 2L), min_present / 2))
  if (nrow(show)) {
    print(data.frame(
      z = round(show$z, 1), beyond = sprintf("%.2f/%.2f", show$same, show$chance),
      loci = round(show$both, 1), identical = round(show$identical, 2),
      present = round(show$present, 2), one_group = round(show$one_group, 2),
      partial = sprintf("%.2f,%.2f", show$partial_1, show$partial_2),
      hosts = sprintf("%d,%d", show$carriers_1, show$carriers_2),
      host = round(show$shared_hosts, 2),
      planted = if (is.null(planted)) "" else paste(show$planted_1, show$planted_2, sep = "|"),
      group_sites = short(show$group_sites), sites_1 = short(show$sites_1, 24),
      sites_2 = short(show$sites_2, 24)
    ), row.names = FALSE, right = FALSE)
    cat("z: of the identical count at those loci, a mean over steps.\n",
        "beyond: share of the loci at which both clones' founders are outside the group's alleles (loci: how many) where the two are identical / by chance.\n",
        "identical: the same over all loci; one_group: steps at which the two are in one group; partial: steps at which each is a partial member of the group.\n", sep = "")
  }
} else {
  cat(sprintf("\nClones near one group (partial members of it, or a z of %.1f or more against it): no pairs\n", near_z))
}
saveRDS(list(clones = clones, groups = groups, near = near, group_sets = group_names$sets,
             clone_sets = clone_names$sets, sample_ids = dat$sample_ids, site = site,
             settings = list(fit = a[2], steps = total_steps, min_members = min_members,
                             min_present = min_present, z_min = z_min, near_z = near_z,
                             mismatch = mismatch)),
        out_path)
cat("\nWrote", out_path, "\n")
