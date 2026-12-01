#' @title Análise de Perfis e Importância de Variáveis
#' @description Identifica automaticamente os perfis observados mais associados
#'   ao desfecho em modelos lineares e lineares generalizados (Logística, Poisson,
#'   Quasipoisson, Gama e Linear Normal). Apresenta importância das variáveis
#'   (via LRT/Deviance ou teste F), efeitos marginais médios por nível/faixa e
#'   ranking de perfis reais com intervalos de confiança de 95%.
#'
#' @param modelo Objeto ajustado da classe \code{glm} ou \code{lm}.
#' @param dados Data frame original. Se \code{NULL}, tenta extrair de \code{modelo$data} ou \code{modelo$model}.
#' @param top Número máximo de perfis a exibir no ranking (padrão \code{10}).
#' @param min_n Número mínimo de observações reais para um perfil entrar no ranking (padrão \code{5}).
#' @param criterio Critério de ordenação do ranking: \code{"pred"} (valor previsto, padrão)
#'   ou \code{"ic_inf"} (limite inferior do IC 95%, penalizando perfis com alta incerteza).
#' @param cortes_continuas Número de faixas para discretizar variáveis contínuas na
#'   composição dos perfis e efeitos por nível (padrão \code{3}, via tercis).
#' @param grafico Lógico. Se \code{TRUE}, exibe gráficos de importância das variáveis
#'   e dos principais perfis com IC 95%.
#'
#' @return Lista invisível contendo os data frames \code{importancia}, \code{niveis} e \code{perfis}.
#' @export
analisar_perfis <- function(modelo,
                            dados = NULL,
                            top = 10,
                            min_n = 5,
                            criterio = c("pred", "ic_inf"),
                            cortes_continuas = 3,
                            grafico = TRUE) {

  if (!inherits(modelo, c("glm", "lm"))) {
    stop("O argumento 'modelo' deve ser um objeto ajustado de classe 'glm' ou 'lm'.")
  }
  criterio <- match.arg(criterio)

  if (is.null(dados)) {
    if (!is.null(modelo$data) && is.data.frame(modelo$data)) {
      dados <- modelo$data
    } else if (!is.null(modelo$model) && is.data.frame(modelo$model)) {
      dados <- modelo$model
    } else {
      stop("Não foi possível extrair os dados do modelo. Informe o argumento 'dados'.")
    }
  }
  if (!is.data.frame(dados)) stop("O argumento 'dados' deve ser um data frame.")

  form <- stats::formula(modelo)
  y_name <- as.character(form[[2]])
  pred_vars <- all.vars(form[[3]])
  if (length(pred_vars) == 0) stop("O modelo não possui variáveis preditoras.")

  # Identificar família e escala do desfecho
  is_glm <- inherits(modelo, "glm")
  fam <- if (is_glm) stats::family(modelo) else stats::gaussian()
  fam_name <- tolower(fam$family)
  linkinv <- fam$linkinv

  tipo_desfecho <- if (fam_name %in% c("binomial", "quasibinomial")) {
    "prob"
  } else if (fam_name %in% c("poisson", "quasipoisson") || grepl("negative binomial", fam_name)) {
    "contagem"
  } else {
    "media"
  }

  rotulo_med <- switch(tipo_desfecho,
    prob = "Prob. Média",
    contagem = "Taxa Média",
    media = "Média Prev."
  )
  rotulo_prev <- switch(tipo_desfecho,
    prob = "Prob. Prev.",
    contagem = "Taxa Prev.",
    media = "Média Prev."
  )

  # Helper de formatação
  .fmt_num <- function(v, digits = 1) {
    if (is.na(v) || is.infinite(v)) return("-")
    formatC(v, format = "f", digits = digits, decimal.mark = ",")
  }
  .fmt_val <- function(v) {
    if (is.na(v) || is.infinite(v)) return("-")
    if (tipo_desfecho == "prob") return(paste0(.fmt_num(v * 100, 1), "%"))
    .fmt_num(v, 2)
  }
  .fmt_p <- function(p) {
    if (is.na(p)) return("-")
    if (p < 0.001) return("< 0,001")
    formatC(p, format = "f", digits = 3, decimal.mark = ",")
  }
  .ast <- function(p) {
    if (is.na(p)) return("")
    if (p < 0.001) return("***")
    if (p < 0.01) return("**")
    if (p < 0.05) return("*")
    return("")
  }
  .pad <- function(s, w, align = "center") {
    s <- as.character(s)
    sp <- w - nchar(s)
    if (sp <= 0) return(s)
    if (align == "left") return(paste0(s, strrep(" ", sp)))
    if (align == "right") return(paste0(strrep(" ", sp), s))
    paste0(strrep(" ", floor(sp / 2)), s, strrep(" ", ceiling(sp / 2)))
  }

  # 1. IMPORTÂNCIA DAS VARIÁVEIS (drop1)
  teste_drop <- if (is_glm && fam_name %in% c("binomial", "poisson", "negative binomial")) "Chisq" else "F"
  d1 <- tryCatch(stats::drop1(modelo, test = teste_drop), error = function(e) NULL)

  df_imp <- NULL
  if (!is.null(d1) && nrow(d1) > 1) {
    d1_sub <- d1[-1, , drop = FALSE]
    stat_col <- if ("LRT" %in% names(d1_sub)) "LRT" else if ("Deviance" %in% names(d1_sub)) "Deviance" else if ("F value" %in% names(d1_sub)) "F value" else names(d1_sub)[ncol(d1_sub) - 1]
    p_col <- if ("Pr(>Chi)" %in% names(d1_sub)) "Pr(>Chi)" else if ("Pr(>F)" %in% names(d1_sub)) "Pr(>F)" else names(d1_sub)[ncol(d1_sub)]
    df_col <- if ("Df" %in% names(d1_sub)) "Df" else names(d1_sub)[1]

    vals_stat <- as.numeric(d1_sub[[stat_col]])
    vals_stat[is.na(vals_stat) | vals_stat < 0] <- 0
    soma_stat <- sum(vals_stat, na.rm = TRUE)
    contrib <- if (soma_stat > 0) (vals_stat / soma_stat) * 100 else rep(0, length(vals_stat))

    df_imp <- data.frame(
      Variavel = rownames(d1_sub),
      Estatistica = vals_stat,
      gl = as.integer(d1_sub[[df_col]]),
      p_valor = as.numeric(d1_sub[[p_col]]),
      Contribuicao = contrib,
      stringsAsFactors = FALSE
    )
    df_imp <- df_imp[order(-df_imp$Contribuicao), , drop = FALSE]
    rownames(df_imp) <- NULL
  }

  # Predições na amostra com IC na escala do link
  dados_validos <- stats::model.frame(modelo)
  # Garantir que temos todas as colunas preditoras originais em dados_base
  dados_base <- dados[stats::complete.cases(dados[, intersect(c(y_name, pred_vars), names(dados)), drop = FALSE]), , drop = FALSE]
  if (nrow(dados_base) == 0) dados_base <- dados_validos

  pred_link <- stats::predict(modelo, newdata = dados_base, type = "link", se.fit = TRUE)
  fit_link <- as.numeric(pred_link$fit)
  se_link <- as.numeric(pred_link$se.fit)

  pred_resp <- linkinv(fit_link)
  ic_inf_resp <- linkinv(fit_link - 1.96 * se_link)
  ic_sup_resp <- linkinv(fit_link + 1.96 * se_link)

  # 2. DISCRETIZAÇÃO DE CONTÍNUAS PARA NÍVEIS E PERFIS
  dados_cat <- data.frame(row.names = seq_len(nrow(dados_base)))
  eh_continua <- logical(length(pred_vars))
  names(eh_continua) <- pred_vars

  for (v in pred_vars) {
    col_v <- dados_base[[v]]
    if (is.numeric(col_v) && length(unique(col_v)) > 6) {
      eh_continua[v] <- TRUE
      probs <- seq(0, 1, length.out = cortes_continuas + 1)
      qs <- unique(stats::quantile(col_v, probs = probs, na.rm = TRUE))
      if (length(qs) >= 3) {
        rotulos <- if (length(qs) == 4) {
          c(
            sprintf("Baixo (<= %s)", .fmt_num(qs[2], 1)),
            sprintf("Médio (%s–%s)", .fmt_num(qs[2], 1), .fmt_num(qs[3], 1)),
            sprintf("Alto (> %s)", .fmt_num(qs[3], 1))
          )
        } else {
          paste0("Faixa ", seq_len(length(qs) - 1))
        }
        dados_cat[[v]] <- as.character(cut(col_v, breaks = qs, include.lowest = TRUE, labels = rotulos))
      } else {
        dados_cat[[v]] <- as.character(col_v)
      }
    } else {
      dados_cat[[v]] <- as.character(col_v)
    }
  }

  # 3. EFEITOS MARGINAIS MÉDIOS POR NÍVEL
  lista_niveis <- list()
  for (v in pred_vars) {
    niveis_v <- unique(dados_cat[[v]])
    for (nv in niveis_v) {
      idx <- which(dados_cat[[v]] == nv)
      lista_niveis[[length(lista_niveis) + 1]] <- data.frame(
        Variavel = if (eh_continua[v]) paste0(v, " (faixas)") else v,
        Nivel = nv,
        n = length(idx),
        Media_Prev = mean(pred_resp[idx], na.rm = TRUE),
        IC_Inf = mean(ic_inf_resp[idx], na.rm = TRUE),
        IC_Sup = mean(ic_sup_resp[idx], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }
  df_niveis <- do.call(rbind, lista_niveis)
  rownames(df_niveis) <- NULL

  # 4. RANKING DE PERFIS OBSERVADOS
  perfil_str <- apply(dados_cat[, pred_vars, drop = FALSE], 1, function(r) paste(r, collapse = " | "))
  tab_perfis <- table(perfil_str)
  n_total_perfis <- length(tab_perfis)
  perfis_unicos <- names(tab_perfis)

  lista_perfis <- vector("list", length(perfis_unicos))
  for (i in seq_along(perfis_unicos)) {
    p_nome <- perfis_unicos[i]
    idx <- which(perfil_str == p_nome)
    lista_perfis[[i]] <- data.frame(
      Perfil = p_nome,
      n = length(idx),
      Pct = (length(idx) / nrow(dados_base)) * 100,
      Pred = mean(pred_resp[idx], na.rm = TRUE),
      IC_Inf = mean(ic_inf_resp[idx], na.rm = TRUE),
      IC_Sup = mean(ic_sup_resp[idx], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  df_perfis_all <- do.call(rbind, lista_perfis)
  df_perfis <- df_perfis_all[df_perfis_all$n >= min_n, , drop = FALSE]
  n_perfis_validos <- nrow(df_perfis)

  if (n_perfis_validos > 0) {
    if (criterio == "ic_inf") {
      df_perfis <- df_perfis[order(-df_perfis$IC_Inf, -df_perfis$Pred), , drop = FALSE]
    } else {
      df_perfis <- df_perfis[order(-df_perfis$Pred, -df_perfis$n), , drop = FALSE]
    }
    rownames(df_perfis) <- NULL
  }

  # 5. IMPRESSÃO PADRONIZADA NO CONSOLE
  nome_mod <- switch(tipo_desfecho,
    prob = "REGRESSÃO LOGÍSTICA",
    contagem = sprintf("MODELO %s", toupper(fam_name)),
    media = sprintf("MODELO %s", toupper(fam_name))
  )

  if (exists(".print_titulo", mode = "function")) {
    .print_titulo(sprintf("ANÁLISE DE PERFIS E IMPORTÂNCIA — %s", nome_mod))
  } else {
    cat(sprintf("\n── ANÁLISE DE PERFIS E IMPORTÂNCIA — %s ──\n\n", nome_mod))
  }

  crit_txt <- if (criterio == "ic_inf") "Limite Inferior do IC 95%" else paste(rotulo_prev, "(IC 95%)")
  cat(sprintf("  Modelo:              %s\n", deparse(form)))
  cat(sprintf("  Nº de Observações:   %d | Perfis únicos: %d (com n >= %d: %d)\n",
              nrow(dados_base), n_total_perfis, min_n, n_perfis_validos))
  cat(sprintf("  Critério de Ranking: %s\n\n", crit_txt))

  # Bloco 1: Importância
  if (!is.null(df_imp)) {
    if (exists(".print_topico", mode = "function")) {
      .print_topico(sprintf("1. IMPORTÂNCIA DAS VARIÁVEIS (Teste %s)", ifelse(teste_drop == "Chisq", "LRT / Deviance", "F")))
    } else {
      cat(sprintf("── 1. IMPORTÂNCIA DAS VARIÁVEIS ──\n"))
    }
    w_i <- c(var = 18, stat = 14, gl = 6, pval = 14, contrib = 17)
    sep_i <- paste0("  ", strrep("\u2500", sum(w_i) + length(w_i) - 1))
    cat(sep_i, "\n  ")
    cat(.pad("Variável", w_i["var"], "left"),
        .pad(ifelse(teste_drop == "Chisq", "Qui² (LRT)", "Estat. F"), w_i["stat"], "center"),
        .pad("gl", w_i["gl"], "center"),
        .pad("p-valor", w_i["pval"], "center"),
        .pad("Contribuição (%)", w_i["contrib"], "center"), "\n", sep = "")
    cat(sep_i, "\n")

    for (i in seq_len(nrow(df_imp))) {
      cat("  ",
          .pad(df_imp$Variavel[i], w_i["var"], "left"),
          .pad(.fmt_num(df_imp$Estatistica[i], 2), w_i["stat"], "center"),
          .pad(df_imp$gl[i], w_i["gl"], "center"),
          .pad(paste(.fmt_p(df_imp$p_valor[i]), .ast(df_imp$p_valor[i])), w_i["pval"], "center"),
          .pad(.fmt_num(df_imp$Contribuicao[i], 1), w_i["contrib"], "center"), "\n", sep = "")
    }
    cat(sep_i, "\n")
    cat("  Notas:\n")
    cat("  Significância: *** p < 0,001   ** p < 0,01   * p < 0,05\n")
    cat("  Contribuição (%): proporção relativa da Deviance/variância explicada.\n\n")
  }

  # Bloco 2: Níveis
  if (exists(".print_topico", mode = "function")) {
    .print_topico("2. EFEITOS MARGINAIS MÉDIOS POR NÍVEL")
  } else {
    cat("── 2. EFEITOS MARGINAIS MÉDIOS POR NÍVEL ──\n")
  }
  w_n <- c(var = 18, niv = 22, n = 7, med = 13, ic = 19)
  sep_n <- paste0("  ", strrep("\u2500", sum(w_n) + length(w_n) - 1))
  cat(sep_n, "\n  ")
  cat(.pad("Variável", w_n["var"], "left"),
      .pad("Nível / Faixa", w_n["niv"], "left"),
      .pad("n", w_n["n"], "center"),
      .pad(rotulo_med, w_n["med"], "center"),
      .pad("IC 95%", w_n["ic"], "center"), "\n", sep = "")
  cat(sep_n, "\n")

  var_ant <- ""
  for (i in seq_len(nrow(df_niveis))) {
    v_atual <- df_niveis$Variavel[i]
    v_show <- if (v_atual == var_ant) "" else v_atual
    var_ant <- v_atual
    ic_txt <- sprintf("[%s; %s]", .fmt_val(df_niveis$IC_Inf[i]), .fmt_val(df_niveis$IC_Sup[i]))
    cat("  ",
        .pad(v_show, w_n["var"], "left"),
        .pad(df_niveis$Nivel[i], w_n["niv"], "left"),
        .pad(df_niveis$n[i], w_n["n"], "center"),
        .pad(.fmt_val(df_niveis$Media_Prev[i]), w_n["med"], "center"),
        .pad(ic_txt, w_n["ic"], "center"), "\n", sep = "")
  }
  cat(sep_n, "\n\n")

  # Bloco 3: Perfis
  if (exists(".print_topico", mode = "function")) {
    .print_topico(sprintf("3. RANKING DOS PERFIS MAIS ASSOCIADOS AO DESFECHO (Top %d)", min(top, n_perfis_validos)))
  } else {
    cat("── 3. RANKING DOS PERFIS MAIS ASSOCIADOS AO DESFECHO ──\n")
  }

  if (n_perfis_validos == 0) {
    cat(sprintf("  Nenhum perfil observado atingiu o mínimo de n >= %d observações.\n  Tente reduzir 'min_n' (ex: min_n = 2).\n\n", min_n))
  } else {
    df_show <- utils::head(df_perfis, top)
    max_p_len <- max(nchar(df_show$Perfil), 25)
    w_p <- c(pos = 6, perf = min(max_p_len + 2, 46), n = 12, prev = 12, ic = 19)
    sep_p <- paste0("  ", strrep("\u2500", sum(w_p) + length(w_p) - 1))
    cat(sep_p, "\n  ")
    cat(.pad("Pos.", w_p["pos"], "left"),
        .pad("Perfil", w_p["perf"], "left"),
        .pad("n (%)", w_p["n"], "center"),
        .pad(rotulo_prev, w_p["prev"], "center"),
        .pad("IC 95%", w_p["ic"], "center"), "\n", sep = "")
    cat(sep_p, "\n")

    for (i in seq_len(nrow(df_show))) {
      n_txt <- sprintf("%d (%s%%)", df_show$n[i], .fmt_num(df_show$Pct[i], 1))
      ic_txt <- sprintf("[%s; %s]", .fmt_val(df_show$IC_Inf[i]), .fmt_val(df_show$IC_Sup[i]))
      p_txt <- df_show$Perfil[i]
      if (nchar(p_txt) > w_p["perf"] - 1) p_txt <- paste0(substr(p_txt, 1, w_p["perf"] - 4), "...")
      cat("  ",
          .pad(paste0(i, "\u00ba"), w_p["pos"], "left"),
          .pad(p_txt, w_p["perf"], "left"),
          .pad(n_txt, w_p["n"], "center"),
          .pad(.fmt_val(df_show$Pred[i]), w_p["prev"], "center"),
          .pad(ic_txt, w_p["ic"], "center"), "\n", sep = "")
    }
    cat(sep_p, "\n")
    cat(sprintf("  Nota: Perfis filtrados por representatividade mínima (n >= %d).\n\n", min_n))
  }

  # Bloco 4: Interpretação
  if (exists(".print_topico", mode = "function")) .print_topico("INTERPRETAÇÃO")
  if (!is.null(df_imp) && nrow(df_imp) > 0) {
    cat(sprintf("  A variável com maior poder explicativo sobre '%s' é '%s'\n  (%s%% da contribuição; p %s).\n\n",
                y_name, df_imp$Variavel[1], .fmt_num(df_imp$Contribuicao[1], 1),
                ifelse(df_imp$p_valor[1] < 0.001, "< 0,001", paste0("= ", .fmt_p(df_imp$p_valor[1])))))
  }
  if (n_perfis_validos > 0) {
    p1 <- df_perfis[1, ]
    cat(sprintf("  O perfil de maior valor previsto combina: %s,\n  alcançando %s (IC 95%%: [%s; %s]; n = %d casos reais).\n\n",
                p1$Perfil, .fmt_val(p1$Pred), .fmt_val(p1$IC_Inf), .fmt_val(p1$IC_Sup), p1$n))
  }

  if (exists(".print_rodape", mode = "function")) .print_rodape() else cat(strrep("\u2500", 78), "\n\n")

  # 6. GRÁFICO
  if (grafico && requireNamespace("ggplot2", quietly = TRUE)) {
    tryCatch({
      plots <- list()
      if (!is.null(df_imp)) {
        df_imp_plot <- df_imp
        df_imp_plot$Variavel <- factor(df_imp_plot$Variavel, levels = rev(df_imp_plot$Variavel))
        p_imp <- ggplot2::ggplot(df_imp_plot, ggplot2::aes(x = Variavel, y = Contribuicao)) +
          ggplot2::geom_col(fill = "#1D3557", width = 0.65) +
          ggplot2::coord_flip() +
          ggplot2::labs(title = "Importância das Variáveis", x = NULL, y = "Contribuição (%)")
        if (exists("meu_tema", mode = "function")) p_imp <- p_imp + meu_tema() else p_imp <- p_imp + ggplot2::theme_minimal()
        plots[[length(plots) + 1]] <- p_imp
      }

      if (n_perfis_validos > 0) {
        df_p_plot <- utils::head(df_perfis, min(top, 8))
        df_p_plot$Label <- paste0(seq_len(nrow(df_p_plot)), "\u00ba ", df_p_plot$Perfil)
        df_p_plot$Label <- factor(df_p_plot$Label, levels = rev(df_p_plot$Label))
        mult <- if (tipo_desfecho == "prob") 100 else 1
        p_prof <- ggplot2::ggplot(df_p_plot, ggplot2::aes(x = Label, y = Pred * mult)) +
          ggplot2::geom_pointrange(ggplot2::aes(ymin = IC_Inf * mult, ymax = IC_Sup * mult), color = "#D90429", size = 0.6) +
          ggplot2::coord_flip() +
          ggplot2::labs(title = "Top Perfis Associados ao Desfecho", x = NULL, y = ifelse(tipo_desfecho == "prob", "Probabilidade Prevista (%)", rotulo_prev))
        if (exists("meu_tema", mode = "function")) p_prof <- p_prof + meu_tema() else p_prof <- p_prof + ggplot2::theme_minimal()
        plots[[length(plots) + 1]] <- p_prof
      }

      if (length(plots) == 2 && requireNamespace("patchwork", quietly = TRUE)) {
        print(plots[[1]] / plots[[2]])
      } else if (length(plots) >= 1) {
        print(plots[[1]])
      }
    }, error = function(e) {
      message("[Aviso] Não foi possível gerar o gráfico de perfis: ", e$message)
    })
  }

  invisible(list(importancia = df_imp, niveis = df_niveis, perfis = df_perfis))
}
