# Code for EM, used by demultiplexTags in classify.R

sum_finite <- function(x) {
    sum(x[is.finite(x)])
}

fit.em <- function(df, init.cos.cut = .9, converge.threshold = 1e-3, max.iter = 1e2,
                   min.cell.fit = 10, max.cell.fit = 1e4, min.quantile.fit = .05,
                   max.quantile.fit = .95, plot = FALSE, tag = NULL) {
    mem.init <- as.numeric(df$cos.umi > init.cos.cut)
    previous <- 0
    m.res <- e.res <- NULL
    glist <- list()
    for (iteration in seq_len(max.iter)) {
        next.m <- m.step(df, posterior.prob = e.res$posterior.prob, mem.init = mem.init,
                         min.cell.fit = min.cell.fit, max.cell.fit = max.cell.fit,
                         min.quantile.fit = min.quantile.fit, max.quantile.fit = max.quantile.fit)
        context <- paste0(if (!is.null(tag)) paste0("Tag ", tag, ", "), "iteration ", iteration)
        if (next.m$fail.fit.I) {
            warning(context, " failed (", next.m$reason, "). ",
                    if (is.null(m.res)) "No fit available. Returning zero positive probabilities."
                    else "Using the last successful fit.", call. = FALSE)
            break
        }
        next.e <- e.step(df, next.m$fit0, next.m$fit1, next.m$pi.vector, plot = plot)
        if (!is.finite(next.e$loglik)) {
            # A later infinite likelihood change invalidates the fit in v1.0.2.
            # An invalid initial posterior instead failed during final assignment.
            if (is.null(m.res) || is.na(next.e$loglik)) {
                stop(context, " produced a non-finite mixture likelihood. ",
                     "Check raw tag counts and the fit for this tag.", call. = FALSE)
            }
            warning(context, " produced a non-finite mixture likelihood. ",
                    "Returning zero positive probabilities.", call. = FALSE)
            m.res <- NULL
            break
        }

        # Keep the two steps together so a failed update cannot replace a valid fit.
        m.res <- next.m
        e.res <- next.e
        if (plot) glist[[iteration]] <- e.res$plot
        change <- abs(e.res$loglik - previous)
        message("Iteration ", iteration, "; Q diff: ", change)
        if (change < converge.threshold) break
        if (iteration == max.iter) message("Max number of iterations reached.")
        previous <- e.res$loglik
        mem.init <- NULL
    }

    if (is.null(m.res)) {
        fit0 <- list(coefficients = NA, theta = NA)
        fit1 <- list(coefficients = NA, theta = NA)
        df$prob0 <- 1
        df$pred0 <- NA
        df$post0 <- 1
        df$prob1 <- 0
        df$pred1 <- NA
        df$post1 <- 0
    } else {
        fit0 <- m.res$fit0
        fit1 <- m.res$fit1
        df$pred0 <- stats::predict(fit0, df, type = "response", se.fit=FALSE)
        df$prob0 <- stats::dnbinom(df$bc.umi, mu=df$pred0, size=fit0$theta)
        df$pred1 <- stats::predict(fit1, df, type = "response", se.fit=FALSE)
        df$prob1 <- stats::dnbinom(df$tt.umi - df$bc.umi, mu=df$pred1, size=fit1$theta)

        neg_c <- df$bc.umi < df$pred0
        df$prob0[neg_c] <- 1 # Match the adjusted score used by e.step().
        pos_c <- (df$tt.umi - df$bc.umi) < df$pred1
        df$prob1[pos_c] = stats::dnbinom(ceiling(df$pred1[pos_c]), mu=df$pred1[pos_c], size=fit1$theta)

        df$post0 <- e.res$posterior.prob[,1]
        df$post1 <- e.res$posterior.prob[,2]
    }

    # Both residual draws precede fitting the next tag, even in Pearson mode.
    df$pearson_residual <- (df[['bc.umi']]-df$pred0)/sqrt(df$pred0 + df$pred0^2/fit0$theta)
    df$rqr <- if (is.null(m.res)) NaN else rqr.nb(df, y = "bc.umi", fit = "pred0", model = fit0)
    df$diff <- df$tt.umi - df$bc.umi
    df$rqr_p <- if (is.null(m.res)) NaN else rqr.nb(df, y = "diff", fit = "pred1", model = fit1)
    return(list(
        df = df,
        plots = glist,
        fit0 = c(fit0$coefficients, theta = fit0$theta),
        fit1 = c(fit1$coefficients, theta = fit1$theta)
    ))
}


plot_em_diagnostics <- function(df) {
    geom_point_plot <- point_layer()
    panel <- function(color, obs, pred) {
        ggplot(df, aes(log(.data$tt.umi), log(.data[[obs]]), color = .data[[color]])) +
            geom_point_plot(size = 1, stroke = 0) +
            geom_point_plot(aes(y = log(.data[[pred]])), color = "grey", size = 1, stroke = 0) +
            scale_color_gradientn(colors = get_gradient_color("BlueGreenRed"))
    }
    df$diff <- df$tt.umi - df$bc.umi
    arrangeGrob(panel("prob0", "bc.umi", "pred0"), panel("prob1", "diff", "pred1"),
                panel("post0", "bc.umi", "pred0"), panel("post1", "diff", "pred1"), ncol = 2)
}

e.step <- function(df, fit0, fit1, pi.vector, plot = FALSE) {
    pred0 <- stats::predict(fit0, df, type = "response", se.fit=FALSE)
    prob0 <- stats::dnbinom(df$bc.umi, mu=pred0, size=fit0$theta)
    pred1 <- stats::predict(fit1, df, type = "response", se.fit=FALSE)
    if (any(!is.finite(pred0)) || any(!is.finite(pred1))) return(list(loglik = NA_real_))
    prob1 <- stats::dnbinom(df$tt.umi - df$bc.umi, mu=pred1, size=fit1$theta)
    neg_c <- df$bc.umi < pred0
    prob0[neg_c] <- 1
    pos_c <- (df$tt.umi - df$bc.umi) < pred1
    prob1[pos_c] = stats::dnbinom(ceiling(pred1[pos_c]), mu=pred1[pos_c], size=fit1$theta)

    pi0 = pi.vector[1]
    pi1 = pi.vector[2]

    comp0 <- pi0 * prob0
    comp1 <- pi1 * prob1
    comp.sum <- comp0 + comp1

    post0 <- comp0/comp.sum
    post1 <- comp1/comp.sum

    comp.sum.ln <- log(comp.sum, base = exp(1))
    comp.sum.ln.sum <- sum(comp.sum.ln)


    # Plotting
    df$pred0 <- pred0
    df$prob0 <- prob0
    df$pred1 <- pred1
    df$prob1 <- prob1
    df$post0 <- post0
    df$post1 <- post1
    if(plot) {
        g1 <- plot_em_diagnostics(df)
    } else {
        g1 <- NULL
    }

    list("loglik" = comp.sum.ln.sum,
         "posterior.prob" = cbind(post0, post1),
         "plot" = g1)
}


#' @importFrom MASS glm.nb
m.step <- function(df, posterior.prob, mem.init = NULL, min.cell.fit = 10, max.cell.fit = 1e4, min.quantile.fit = .05, max.quantile.fit = .95) {
    if(!is.null(mem.init)) {
        df$mem.iter = mem.init
        pi0 <- sum_finite(df$mem.iter == 0) / length(df$mem.iter)
        pi1 <- sum_finite(df$mem.iter == 1) / length(df$mem.iter)
    } else {
        post0 <- posterior.prob[,1]
        post1 <- posterior.prob[,2]
        df$mem.iter = as.numeric(post1 > 0.5)
        pi0 <- sum_finite(post0) / length(df$mem.iter)
        pi1 <- sum_finite(post1) / length(df$mem.iter)
    }

    fit0 <- fit1 <- NULL
    reason <- NULL
    if (anyNA(df$mem.iter)) {
        reason <- "missing membership values"
    } else if (sum(df$mem.iter == 1) < min.cell.fit) {
        reason <- paste("fewer than", min.cell.fit, "positive cells")
    } else if (sum(df$mem.iter == 0) < min.cell.fit) {
        reason <- paste("fewer than", min.cell.fit, "negative cells")
    } else {
        min.tt.umi = stats::quantile(df$tt.umi, min.quantile.fit)
        max.tt.umi = stats::quantile(df$tt.umi, max.quantile.fit)
        df <- df[df$tt.umi >= min.tt.umi & df$tt.umi <= max.tt.umi, ,drop=F]
        if(sum(df$mem.iter==0) > max.cell.fit) {
            df_fit0 = df[sample(which(df$mem.iter ==0), max.cell.fit), ]
        } else {
            df_fit0 = df[df$mem.iter == 0, ]
        }
        if(sum(df$mem.iter==1) > max.cell.fit) {
            df_fit1 = df[sample(which(df$mem.iter ==1), max.cell.fit), ]
        } else {
            df_fit1 = df[df$mem.iter ==1, ]
        }
        tryCatch({
            fit0 = glm.nb("bc.umi~log(tt.umi)", df_fit0, link = log)
            fit1 = glm.nb("(tt.umi - bc.umi)~log(tt.umi)", df_fit1, link = log)
        }, error = function(e) {
            reason <<- conditionMessage(e)
        })
    }

    list("fit0" = fit0,
         "fit1" = fit1,
         "pi.vector" = c(pi0,pi1),
         "fail.fit.I" = as.integer(!is.null(reason)),
         "reason" = reason)
}
