#' About UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd 
#'
#' @importFrom shiny NS tagList 
mod_about_ui <- function(id) {
  ns <- NS(id)
  div( style = "display: flex; justify-content: space-between",
      div(  tagList(
        h2("About"),
        p(textOutput(ns("title"))),
        p(textOutput(ns("description"))),
        tags$dl(
          tags$dt("Version"),
          tags$dd(textOutput(ns("version"), inline = TRUE)),
          tags$dt("Authors"),
          tags$dd("Carina Keuters, Leibniz Institute of Plant Biochemistry"),
          tags$dt("Source code"),
          tags$dd(tags$a(href = "https://github.com/cKeuters/MS2Search",
                         "GitHub: https://github.com/cKeuters/MS2Search", target = "_blank"))
        )
      )),
      div(
        tags$img(src = "www/logo_ipb_en.png", width = "400px", heigth = "auto")
      )
 )
}


    
#' About Server Functions
#'
#' @importFrom utils packageVersion packageDescription
#' @noRd 
mod_about_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    output$version <- renderText({
      as.character(utils::packageVersion(golem::get_golem_options("pkg_name") %||%
                                           "MS2Search"))
    })
    
    output$description <- renderText({
      as.character(utils::packageDescription(golem::get_golem_options("pkg_name") %||%
                                           "MS2Search")$Descriptio)
    })
    output$title <- renderText({
      as.character(utils::packageDescription(golem::get_golem_options("pkg_name") %||%
                                               "MS2Search")$Title)
    })
  })
}