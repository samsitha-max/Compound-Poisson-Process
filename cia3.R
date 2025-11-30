library(shiny)
library(ggplot2)

ui <- fluidPage(
  titlePanel("Compound Poisson Process: S(t) with Exp Interarrivals & Exp Jumps"),
  
  sidebarLayout(
    sidebarPanel(
      numericInput("lambda", "Interarrival rate λ:", value = 1, min = 0.0001, step = 0.1),
      numericInput("beta", "Jump rate β (Exp):", value = 1, min = 0.0001, step = 0.1),
      sliderInput("t", "Time t:", min = 0.1, max = 2000, value = 100, step = 0.1),
      numericInput("nSamples", "Number of samples:", value = 20000, min = 100, max = 300000, step = 100),
      checkboxInput("show0mass", "Show estimated mass at 0", value = TRUE),
      actionButton("resim", "Resimulate")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Histogram", plotOutput("histPlot", height = "500px")),
        tabPanel("Summary", verbatimTextOutput("summary")),
        tabPanel("Density Formula", htmlOutput("formula"))
      )
    )
  )
)

server <- function(input, output, session) {
  
  # -------- Efficient vectorised simulation --------
  simulate_S <- function(lambda, beta, t, n) {
    # Number of jumps for each sample
    counts <- rpois(n, lambda * t)
    
    # Fast vectorised simulation of all exponentials
    total_jumps <- sum(counts)
    if (total_jumps == 0) {
      return(list(S = numeric(n), counts = counts))
    }
    
    jumps <- rexp(total_jumps, rate = beta)
    
    # Split jumps according to counts
    S <- numeric(n)
    S[counts > 0] <- sapply(split(jumps, rep(seq_len(n), counts)), sum)
    
    list(S = S, counts = counts)
  }
  
  sims <- reactiveVal(NULL)
  
  observeEvent(
    list(input$resim, input$lambda, input$beta, input$t, input$nSamples),
    {
      sims(simulate_S(input$lambda, input$beta, input$t, input$nSamples))
    },
    ignoreNULL = FALSE
  )
  
  # -------- Histogram --------
  output$histPlot <- renderPlot({
    out <- sims()
    if (is.null(out)) return(NULL)
    
    S <- out$S
    
    df <- data.frame(S = S)
    
    p <- ggplot(df, aes(x = S)) +
      geom_histogram(bins = 80, color = "black", fill = "skyblue") +
      labs(
        title = sprintf("Histogram of S(t);  λ=%g, β=%g, t=%g", 
                        input$lambda, input$beta, input$t),
        x = "S(t)", y = "Frequency"
      )
    
    # Zoom in when distribution is extremely wide
    if (input$t > 500) {
      max_x <- quantile(S, 0.995)
      p <- p + coord_cartesian(xlim = c(0, max_x))
    }
    
    p
  })
  
  # -------- Summary statistics --------
  output$summary <- renderPrint({
    out <- sims()
    if (is.null(out)) return(NULL)
    
    S <- out$S
    
    cat("--------------------------------------------------\n")
    cat("Simulation Summary for S(t)\n")
    cat("--------------------------------------------------\n")
    if (input$show0mass)
      cat("Estimated P(S = 0) = ", mean(S == 0), "\n")
    
    cat("Sample mean      = ", mean(S), "\n")
    cat("Sample variance  = ", var(S), "\n\n")
    
    cat("------ Theoretical Moments ------\n")
    cat("E[S(t)] = λ t / β     = ", input$lambda * input$t / input$beta, "\n")
    cat("Var[S(t)] = λ t / β²  = ", input$lambda * input$t / (input$beta^2), "\n")
  })
  
  # -------- Formula display --------
  output$formula <- renderUI({
    HTML('
      <h4>Distribution of S(t)</h4>
      <p>
      If <em>N(t)</em> ~ Poisson(λt) and jumps X<sub>i</sub> ~ Exp(β),  
      then S(t) = Σ X<sub>i</sub> has the following distribution:
      </p>
      <p>
      <strong>Atom at 0:</strong><br>
      P(S(t)=0) = e<sup>-λt</sup>
      </p>
      <p>
      <strong>Continuous density for s > 0:</strong><br>
      f<sub>S(t)</sub>(s) =
      e<sup>-(λ t + β s)</sup>
      √((λ t β)/s) · I<sub>1</sub>( 2 √(λ t β s) )
      </p>
      <p>
      where I<sub>1</sub> is the modified Bessel function of the first kind.
      </p>
    ')
  })
}

shinyApp(ui, server)

