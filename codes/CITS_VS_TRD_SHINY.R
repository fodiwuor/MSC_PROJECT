# =========================================================
# app.R -- expanded PLOS ONE results dashboard (shinyapps.io)
# No package installation, simulation or model fitting in app.
# =========================================================
options(repos = c(CRAN = "https://cloud.r-project.org"))
required_packages <- c("shiny","shinydashboard","dplyr","tidyr","stringr",
                       "DT","readr","jsonlite","httr")
missing_pkgs <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)>0)
  stop("Missing packages: ",paste(missing_pkgs,collapse=", "))
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(DT)
  library(readr)
  library(jsonlite)
  library(httr)
})

# 1) GitHub settings -- unchanged
GITHUB_USER   <- "fodiwuor"
GITHUB_REPO   <- "MSC_PROJECT"
GITHUB_BRANCH <- "main"
GITHUB_FOLDER <- "data"
DATA_FILE     <- "perfRshiny.csv"
APP_RELEASE   <- "Expanded dashboard V2"
EXPECTED_SCHEMA <- "R2_6_shiny_V1"
# Set only for local testing. Hosted deployments still use GitHub by default.
LOCAL_CSV <- Sys.getenv("CITS_SHINY_LOCAL_CSV", unset="")

# 2) GitHub helpers
gh_api_contents <- function() {
  api <- sprintf("https://api.github.com/repos/%s/%s/contents/%s?ref=%s",
                 GITHUB_USER,GITHUB_REPO,GITHUB_FOLDER,GITHUB_BRANCH)
  res <- httr::GET(api,httr::add_headers(
    "User-Agent"="R-shiny","Accept"="application/vnd.github+json",
    "Cache-Control"="no-cache"),
    httr::timeout(30))
  txt <- httr::content(res,as="text",encoding="UTF-8")
  if(httr::status_code(res)!=200) stop("GitHub request failed (",httr::status_code(res),").")
  jsonlite::fromJSON(txt,flatten=TRUE)
}
gh_download_url <- function(items,filename) {
  hit <- items[items$name==filename,,drop=FALSE]
  if(nrow(hit)==0) stop("CSV not found in GitHub repo.")
  hit$download_url[1]
}
download_to_temp <- function(url) {
  tf <- tempfile(fileext=".csv")
  res <- httr::GET(url,httr::add_headers("Cache-Control"="no-cache"),
                   httr::write_disk(tf,overwrite=TRUE),httr::timeout(60))
  if(httr::status_code(res)!=200) {
    unlink(tf)
    stop("Download failed")
  }
  tf
}

investigations <- c("Primary scenarios","Unequal autocorrelation",
 "Varying innovation correlation","Temporal coefficient reduction",
 "Covariate coefficient reduction","Both coefficients reduced",
 "Standard error sensitivity","Poisson versus negative binomial CITS")
investigation_labels <- investigations
investigation_labels[2] <- "Unequal autocorrelation (control ρZ = 0.4)"
investigation_labels[4] <- "Reduction in temporal coefficients"
investigation_labels[5] <- "Reduction in covariate coefficients"
investigation_labels[6] <- "Joint reduction in both coefficients"
investigation_labels[7] <- "Standard error sensitivity (SE1–SE6)"
investigation_choices <- stats::setNames(investigations,investigation_labels)
measures <- c("Point estimate","Bias","Coverage","Power","Type I error",
              "MSE","Standard error (SE)","Convergence")
numeric_cols <- c("rho","n","true_val","rho_Z","alpha","time_multiplier",
 "X1_multiplier","reduction_pct","R_total","R_fit_converged","R_valid",
 "Policy_estimate","Bias","MCSE_Bias","MSE","MCSE_MSE","Empirical_SE",
 "MCSE_Empirical_SE","Model_based_SE","MCSE_Model_based_SE","SE_ratio","MCSE_SE_ratio",
 "Coverage_pct","MCSE_Coverage_pct","Power_pct","MCSE_Power_pct",
 "Type1_pct","MCSE_Type1_pct","Bias_MC95_lower","Bias_MC95_upper",
 "Absolute_bias","Absolute_bias_MC95_lower","Absolute_bias_MC95_upper",
 "Relative_bias_pct","MCSE_Relative_bias_pct","Relative_bias_MC95_lower",
 "Relative_bias_MC95_upper","Absolute_percentage_bias",
 "Absolute_percentage_bias_MC95_lower","Absolute_percentage_bias_MC95_upper",
 "Absolute_percentage_bias_MCSE_delta")
character_cols <- c("Schema_version","Investigation","Method","Method_code",
 "Control_design","EstimandScenario","SE_specification","Replication_scope")
# Keep numerical precision in the CSV; format only the presentation layer.
fmt <- function(x, digits=4L) {
  out <- rep("",length(x))
  ok <- is.finite(x)
  out[ok] <- sprintf(paste0("%.",digits,"f"),x[ok])
  out
}
pair <- function(x,se,digits=4L,se_digits=digits) {
  out <- fmt(x,digits)
  ok <- is.finite(x)&is.finite(se)
  out[ok] <- paste0(out[ok]," (",fmt(se[ok],se_digits),")")
  out
}
interval <- function(x,lo,hi,digits=4L) {
  out <- fmt(x,digits)
  ok <- is.finite(x)&is.finite(lo)&is.finite(hi)
  out[ok] <- paste0(out[ok]," [",fmt(lo[ok],digits),", ",fmt(hi[ok],digits),"]")
  out
}

# 3) UI -- retain original dashboard structure and author details.
ui <- dashboardPage(
 dashboardHeader(title="Results Dashboard"),
 dashboardSidebar(
   sidebarMenu(menuItem("Results Table",tabName="tbl",icon=icon("table"))),
   tags$div(style="padding:6px 15px;color:#fff;font-size:12px;", APP_RELEASE),
   selectInput("investigation_sel","Simulation investigation",
               choices=investigation_choices,selected=investigations[1]),
   selectInput("table_sel","Select results table to view",choices=measures,
               selected="Point estimate"),
   uiOutput("filters_ui"),
   tags$div(style="padding:10px; font-size:12px; line-height:1.35;",
     tags$b("Authors:"),tags$br(),
     "Fredrick Orwa",tags$sup("*"),", Charles Mutai, Ann Mwangi",tags$br(),
     tags$b("Affiliation:"),tags$br(),
     "Department of Mathematics, Physics, and Computing, Moi University, Kenya",tags$br(),
     tags$b("Emails:"),tags$br(),
     "orwafredrick95@gmail.com; charlimtai@gmail.com; annwsum@gmail.com",tags$br(),
     tags$b("*Corresponding author"),tags$br(),
     tags$b("GitHub:")," ",
     tags$a(href="https://github.com/fodiwuor/MSC_PROJECT/tree/main/data",
            "data folder",target="_blank"))
 ),
 dashboardBody(
   tabItems(tabItem(tabName="tbl",
     box(width=12,title=textOutput("tbl_title"),
         tags$p(tags$strong(APP_RELEASE)),
         uiOutput("data_status"),
         tags$details(tags$summary("Available simulation investigations and row counts"),
                      tableOutput("investigation_inventory")),
         uiOutput("table_note"),textOutput("row_count"),
         downloadButton("download_filtered","Download filtered results"),
         downloadButton("download_all","Download complete results"),
         tags$hr(),
         DTOutput("tbl_out"))
   ))
 )
)

# 4) Server
server <- function(input,output,session) {
  data_result <- reactive({
    tryCatch({
      if(nzchar(LOCAL_CSV)) {
        if(!file.exists(LOCAL_CSV)) stop("Local validation CSV not found. Check CITS_SHINY_LOCAL_CSV.")
        tf <- LOCAL_CSV
        source_label <- "Local validation CSV"
      } else {
        items <- gh_api_contents()
        tf <- download_to_temp(gh_download_url(items,DATA_FILE))
        on.exit(unlink(tf),add=TRUE)
        sha <- items$sha[items$name==DATA_FILE]
        source_label <- paste0("GitHub: ",GITHUB_USER,"/",GITHUB_REPO,"/",GITHUB_FOLDER,"/",DATA_FILE,
                               if(length(sha)==1L && !is.na(sha)) paste0(" (blob ",substr(sha,1,10),")") else "")
      }
      d <- readr::read_csv(tf,show_col_types=FALSE,name_repair="minimal",
        col_types=readr::cols(.default=readr::col_character()),
        na=c("","NA"))
      missing <- setdiff(c(character_cols,numeric_cols),names(d))
      if(length(missing)) stop("The selected CSV uses an older schema. Generate the V48 perfRshiny.csv and use that file. Missing fields: ",
                               paste(missing,collapse=", "))
      if(!nrow(d) || !all(!is.na(d$Schema_version) & d$Schema_version==EXPECTED_SCHEMA))
        stop("Unexpected export schema. Upload the matching V48 perfRshiny.csv.")
      for(nm in numeric_cols) {
        parsed <- suppressWarnings(as.numeric(d[[nm]]))
        if(any(!is.na(d[[nm]]) & !is.finite(parsed)))
          stop("Non-numeric value in ",nm)
        d[[nm]] <- parsed
      }
      if(!setequal(unique(d$Investigation),investigations))
        stop("The CSV does not contain all eight expected investigations. Missing: ",
             paste(setdiff(investigations,unique(d$Investigation)),collapse=", "))
      fixed <- d[d$Investigation=="Unequal autocorrelation" &
                   d$Method_code=="CITS_0.4_constant",,drop=FALSE]
      if(!nrow(fixed) || !all(is.finite(fixed$rho_Z)&abs(fixed$rho_Z-0.4)<1e-10))
        stop("The unequal-autocorrelation investigation lacks the fixed-control results (ρZ=0.4).")
      se <- d[d$Investigation=="Standard error sensitivity",,drop=FALSE]
      if(!setequal(unique(se$SE_specification),paste0("SE",1:6)))
        stop("The CSV does not contain all six SE specifications.")
      pp <- d[d$Investigation=="Poisson versus negative binomial CITS",,drop=FALSE]
      if(!setequal(unique(pp$Method_code),c("CITS","CITS_Poisson")))
        stop("The CSV is missing one of the two Poisson benchmark methods.")
      for(inv in c("Primary scenarios","Poisson versus negative binomial CITS")) {
        ef <- d$EstimandScenario[d$Investigation==inv]
        if(!all(c("Null","Small","Moderate","Large") %in% ef))
          stop("One or more effect sizes missing in ",inv)
      }
      # Distinguish fixed-control and matched-control CITS in the UI and
      # filtered downloads without changing the original numeric CSV fields.
      d$Method_display <- d$Method
      d$Method_display[d$Method_code=="CITS_0.4_constant"] <-
        "Negative binomial CITS (fixed ρZ = 0.4)"
      d$Method_display[d$Method_code=="CITS" &
        d$Investigation=="Unequal autocorrelation"] <-
        "Negative binomial CITS (matched ρY = ρZ)"
      stopifnot(!anyDuplicated(d[c("Investigation","Method_code","rho","n",
                                   "EstimandScenario","SE_specification")]),
                all(d$R_valid>=0 & d$R_valid<=d$R_fit_converged &
                    d$R_fit_converged<=d$R_total))
      list(data=d,error=NULL,source=source_label)
    },error=function(e) list(data=NULL,error=conditionMessage(e),source=NULL))
  })
  dat_all <- reactive({
    obj <- data_result()
    validate(need(!is.null(obj$data),if(is.null(obj$error)) "Data unavailable." else obj$error))
    obj$data
  })
  output$data_status <- renderUI({
    obj <- data_result()
    if(is.null(obj$data)) return(tags$div(class="alert alert-danger",
      tags$strong("Data validation failed. "),obj$error))
    tags$div(class="alert alert-success",tags$strong("Data validation passed: "),
      paste0(length(unique(obj$data$Investigation))," investigations; ",
             format(nrow(obj$data),big.mark=",")," result rows. "),
      tags$br(),obj$source)
  })
  output$investigation_inventory <- renderTable({
    d <- dat_all()
    data.frame(Investigation=investigation_labels,
      Rows=as.integer(table(factor(d$Investigation,levels=investigations))),
      check.names=FALSE)
  },striped=TRUE,spacing="s",rownames=FALSE)
  investigation_data <- reactive({
    req(input$investigation_sel)
    d <- dat_all()
    d[d$Investigation==input$investigation_sel,,drop=FALSE]
  })

  # Named, investigation-specific controls. NA indicates not applicable
  # (e.g. the multivariable model does not use a control series).
  filter_options <- function(x) {
    vals <- sort(unique(x[!is.na(x)]))
    c("All",as.character(vals),if(anyNA(x)) "Not applicable")
  }
  output$filters_ui <- renderUI({
    d <- investigation_data()
    rho_choices <- sort(unique(d$rho))
    tagList(
      checkboxGroupInput("rho_sel","Outcome autocorrelation (ρY)",
                         choices=rho_choices,selected=rho_choices),
      selectInput("n_sel","Length of series (n)",choices=filter_options(d$n)),
      selectInput("m_sel","Method",choices=filter_options(d$Method_display)),
      selectInput("eff_sel","Effect size",
        choices=c("All",intersect(c("Null","Small","Moderate","Large"),unique(d$EstimandScenario)))),
      selectInput("control_sel","Control design",choices=filter_options(d$Control_design)),
      selectInput("rhoz_sel","Control autocorrelation (ρZ)",choices=filter_options(d$rho_Z)),
      if(input$investigation_sel=="Varying innovation correlation")
        selectInput("alpha_sel","Innovation correlation (α)",choices=filter_options(d$alpha)),
      if(input$investigation_sel %in% c("Temporal coefficient reduction",
         "Covariate coefficient reduction","Both coefficients reduced"))
        selectInput("reduction_sel","Coefficient reduction (%)",choices=filter_options(d$reduction_pct)),
      if(input$investigation_sel=="Standard error sensitivity")
        selectInput("se_sel","Standard error specification",choices=c("All",paste0("SE",1:6)),selected="All")
    )
  })
  apply_choice <- function(d,field,choice) {
    if(is.null(choice)||identical(choice,"All")) return(d)
    keep <- if(identical(choice,"Not applicable")) is.na(d[[field]]) else
      !is.na(d[[field]]) & as.character(d[[field]])==choice
    d[keep,,drop=FALSE]
  }
  dat_filt <- reactive({
    d <- investigation_data()
    if(!is.null(input$rho_sel)) d <- d[d$rho %in% as.numeric(input$rho_sel),,drop=FALSE]
    d <- apply_choice(d,"n",input$n_sel)
    d <- apply_choice(d,"Method_display",input$m_sel)
    d <- apply_choice(d,"EstimandScenario",input$eff_sel)
    d <- apply_choice(d,"Control_design",input$control_sel)
    d <- apply_choice(d,"rho_Z",input$rhoz_sel)
    if(input$investigation_sel=="Varying innovation correlation")
      d <- apply_choice(d,"alpha",input$alpha_sel)
    if(input$investigation_sel %in% c("Temporal coefficient reduction",
       "Covariate coefficient reduction","Both coefficients reduced"))
      d <- apply_choice(d,"reduction_pct",input$reduction_sel)
    if(input$investigation_sel=="Standard error sensitivity")
      d <- apply_choice(d,"SE_specification",input$se_sel)
    d
  })
  view_rows <- reactive({
    d <- dat_filt()
    # Power and Type I error are disjoint. Do not display invented null
    # results for sensitivity scenarios for which no null data were fitted.
    if(input$table_sel=="Power") d <- d[d$true_val!=0,,drop=FALSE]
    if(input$table_sel=="Type I error") d <- d[d$true_val==0,,drop=FALSE]
    if(input$table_sel %in% c("Point estimate","Bias","MSE"))
      d <- d[d$SE_specification=="SE2",,drop=FALSE]
    d[order(match(d$EstimandScenario,c("Null","Small","Moderate","Large")),
            d$rho,d$n,d$Method,d$Control_design,d$alpha,d$reduction_pct,
            d$SE_specification),,drop=FALSE]
  })
  pick_table_cols <- function(d,which) {
    v <- data.frame("Autocorrelation (ρY)"=d$rho,
      "Length of series (n)"=d$n,"Estimand scenario"=d$EstimandScenario,
      "Method"=d$Method_display,"Control design"=d$Control_design,
      "Control autocorrelation (ρZ)"=d$rho_Z,check.names=FALSE)
    if(any(!is.na(d$alpha))) v[["Innovation correlation (α)"]] <- d$alpha
    if(input$investigation_sel %in% c("Temporal coefficient reduction",
       "Covariate coefficient reduction","Both coefficients reduced")) {
      v[["Reduction (%)"]] <- d$reduction_pct
      v[["Time coefficient multiplier"]] <- d$time_multiplier
      v[["Covariate coefficient multiplier"]] <- d$X1_multiplier
    }
    v[["SE specification"]] <- d$SE_specification
    v[["True intervention effect"]] <- fmt(d$true_val)
    if(which=="Point estimate") {
      v[["Policy effect estimate (Empirical SE)"]] <- pair(d$Policy_estimate,d$Empirical_SE)
    } else if(which=="Bias") {
      v[["Signed bias (MCSE)"]] <- pair(d$Bias,d$MCSE_Bias)
      v[["Signed bias [95% MC interval]"]] <- interval(d$Bias,d$Bias_MC95_lower,d$Bias_MC95_upper)
      v[["Absolute bias"]] <- fmt(d$Absolute_bias)
      v[["Absolute bias [95% MC interval]"]] <- interval(d$Absolute_bias,
         d$Absolute_bias_MC95_lower,d$Absolute_bias_MC95_upper)
      v[["Relative bias % (MCSE)"]] <- pair(d$Relative_bias_pct,d$MCSE_Relative_bias_pct,2L)
      v[["Relative bias % [95% MC interval]"]] <- interval(d$Relative_bias_pct,
         d$Relative_bias_MC95_lower,d$Relative_bias_MC95_upper,2L)
      v[["Absolute percentage bias [95% MC interval]"]] <- interval(d$Absolute_percentage_bias,
         d$Absolute_percentage_bias_MC95_lower,d$Absolute_percentage_bias_MC95_upper,2L)
    } else if(which=="Coverage") {
      v[["Coverage 95% (MCSE), %"]] <- pair(d$Coverage_pct,d$MCSE_Coverage_pct,2L)
    } else if(which=="Power") {
      v[["Power (MCSE), %"]] <- pair(d$Power_pct,d$MCSE_Power_pct,2L)
    } else if(which=="Type I error") {
      v[["Type I error (MCSE), %"]] <- pair(d$Type1_pct,d$MCSE_Type1_pct,2L)
    } else if(which=="MSE") {
      v[["Mean square error (MCSE)"]] <- pair(d$MSE,d$MCSE_MSE)
    } else if(which=="Standard error (SE)") {
      v[["Empirical SE (MCSE)"]] <- pair(d$Empirical_SE,d$MCSE_Empirical_SE)
      v[["Model-based SE (MCSE)"]] <- pair(d$Model_based_SE,d$MCSE_Model_based_SE)
      v[["Model-based / empirical SE (MCSE)"]] <- pair(d$SE_ratio,d$MCSE_SE_ratio)
    }
    v[["Total replications"]] <- d$R_total
    v[["Converged fits"]] <- d$R_fit_converged
    v[["Valid replications"]] <- d$R_valid
    if(which=="Convergence") {
      v[["Fit convergence (%)"]] <- fmt(100*d$R_fit_converged/d$R_total,2L)
      v[["Valid replications (%)"]] <- fmt(100*d$R_valid/d$R_total,2L)
    }
    if(input$investigation_sel=="Poisson versus negative binomial CITS")
      v[["Replication scope"]] <- d$Replication_scope
    v
  }
  output$tbl_title <- renderText({
    req(input$investigation_sel,input$table_sel)
    paste(investigation_labels[match(input$investigation_sel,investigations)],"—",input$table_sel)
  })
  output$table_note <- renderUI({
    req(input$table_sel,input$investigation_sel)
    notes <- c("Parentheses contain Monte Carlo standard errors (MCSE), except the point estimate table, where they contain empirical SE.")
    if(input$table_sel=="Bias") notes <- c(notes,
      "Intervals are pointwise approximate 95% Monte Carlo intervals for signed bias, transformed for absolute and percentage bias. Percentage bias is undefined under the null (blank).")
    if(input$table_sel %in% c("Coverage","Power","Type I error")) notes <- c(notes,
      "MCSE is in percentage points. Power refers to non-null effects; Type I error to the null. A zero plug-in MCSE at an observed rate of 0% or 100% does not imply certainty.")
    if(input$table_sel=="Standard error (SE)") notes <- c(notes,
      "Model-based SE is the root mean squared reported SE; the SE ratio is model-based divided by empirical SE.")
    if(input$investigation_sel=="Standard error sensitivity") notes <- c(notes,
      "SE1–SE6 use the replications valid for each specification. Point estimates, bias and MSE are available for SE2 only in this export.")
    if(input$investigation_sel=="Poisson versus negative binomial CITS") notes <- c(notes,
      "Both models use the same shared valid replications and reference SE2.")
    if(input$investigation_sel %in% investigations[2:6]) notes <- c(notes,
      "The primary-method comparator is included at the available scenario keys. Null results are not generated for control-quality departures. Fields not applicable to multivariable NB are blank.")
    notes <- c(notes,"CSV downloads retain unrounded numeric estimates and uncertainty. The filtered download follows sidebar filters and the chosen measure/effect eligibility, not the table's search box.")
    tags$div(style="font-size:12px;color:#555;",lapply(notes,tags$p))
  })
  output$row_count <- renderText(paste(nrow(view_rows()),"matching result rows"))
  output$tbl_out <- renderDT({
    d <- view_rows()
    if(!nrow(d))
      return(DT::datatable(data.frame(Message="No available results match these filters."),
                          rownames=FALSE,options=list(dom="t")))
    DT::datatable(pick_table_cols(d,input$table_sel),rownames=FALSE,
                  escape=TRUE,options=list(pageLength=25,scrollX=TRUE,autoWidth=TRUE))
  })
  output$download_filtered <- downloadHandler(
    filename=function() paste0("perfRshiny_filtered_",Sys.Date(),".csv"),
    content=function(file) write.csv(view_rows(),file,row.names=FALSE,na="",fileEncoding="UTF-8"))
  output$download_all <- downloadHandler(
    filename=function() paste0("perfRshiny_complete_",Sys.Date(),".csv"),
    content=function(file) write.csv(dat_all(),file,row.names=FALSE,na="",fileEncoding="UTF-8"))
}
message(APP_RELEASE," | Expected data schema: ",EXPECTED_SCHEMA,
        " | Data source: ",if(nzchar(LOCAL_CSV)) "local validation CSV" else "GitHub")
shinyApp(ui,server)
