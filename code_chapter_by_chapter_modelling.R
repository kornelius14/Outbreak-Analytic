library(deSolve)

#chapter2: how are models set up? An introduction to difference equation
#an influenza epidemic in closed population

library(ggplot2)
ibrary(tidyr)
library(tidyverse)

#define parameters
#input parameters
params <- list(
  t_setp = 1,
  N = 10e5,
  pre_infous <- 2,
  ave_infous <- 2,
  R0 = 2,
  n_days = 200
)

# Model function

run_seir <- function(params) {
  with(params, {
    #derived parameteres 
    # all rates are per time step, so they are multiplied by t_step
    beta <- R0 * t_step / (ave_infous*N) #effective contact rate per pair
    infous_rate <- t_step/pre_infous # rate E -> I (f)
    recovery_rate <- t_step / ave_infous # rate I -> R (r)
    
    #empty vectors to store the results
    n_steps <- n_days / t_step
    S <- numeric(n_steps + 1)
    E <- numeric(n_steps + 1)
    I <- numeric(n_steps + 1)
    R <- numeric (n_steps + 1)
    new_infns <- rep(NA_real_, n_steps + 1)
    new_infous <- rep(NA_real_, n_steps + 1)
    
    # Initial values (row 55 in excel)
    S[1] <- N - 1
    I[1] <- 1
    
    #Loop over time steps
    for(t in 1:n_steps) {
      infections <- beta *S[t]*I[t] #S->E
      onsets <- infous_rate * E[t] #E->I
      recoveries <- recovery_rate * I[t] #I -> R
      
      S[t+1] <- S[t] - infections
      E[t+1] <- E[t] + infections - onsets
      I[t+1] <- I[t] + onsets - recoveries
      R[t+1] <- R[t] + recoveries
      new_infns[t+1] <- infections
      new_infous[t+1] <- onsets
    }
    #Return a tidy tibble
    tibble(
      time = (0:n_steps) * t_step,
      S,E,I,R,
      new_infns, new_infous
    ) %>% 
      mutate( total = S + E + I + R)
  })
}

seir_out <- run_seir(params)

# Look at the first rows
head(seir_out)


# Figure 1 (= Figure 2.8 in the book) -------------------------------------
seir_out %>%
  mutate(new_infous_x10 = new_infous * 10) %>%
  select(time,
         `Susceptible`                          = S,
         `Immune`                               = R,
         `New infectious persons per day (x10)` = new_infous_x10) %>%
  pivot_longer(cols = -time, names_to = "measure", values_to = "number") %>%
  ggplot(aes(x = time, y = number, colour = measure)) +
  geom_line(linewidth = 1, na.rm = TRUE) +
  labs(
    title  = "Model 2.1: SEIR model for influenza (R0 = 2)",
    x      = "Time (days)",
    y      = "Number of persons",
    colour = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")


# Exercise 1a: does the population size change? --------------------------
# It should not: this is a closed population
seir_out %>%
  summarise(min_total = min(total),
            max_total = max(total))

seir_out



#derived parameters
beta <- R0*t_step / (ave_infous * N) # see sebastian funk tutorial about Rt
infous_rate <- t_step / ave_preinfous
recovery_rate <- t_step/ave_infous

#initial value
days[1] <- 0
S[1] <- N-1
E[1] <- 0
I[1] <- 1
R[1] <- 0
new_infections[1] <- NA
new_infous[1] <- NA 

sir <- function(t, y, parameters) {
  with(as.list(c(y, parameters)), {
    dS <- mu * (N - S) - beta * S * I / N
    dI <- beta * S * I / N - (mu + gamma) * I
    dR <- gamma * I - mu * R
    list(c(dS, dI, dR))
  })
}

times <- seq(0, 0.5, by = 1/365)               # half a year, in daily steps (units = years)

paras <- c(mu = 0,                              # no births or deaths
           N = 1,                               # population as proportions
           R0 = 4,
           gamma = 365/14)                      # 14-day infectious period, per year
paras["beta"] <- paras["R0"] * (paras["gamma"] + paras["mu"])

start <- c(S = 0.999, I = 0.001, R = 0) * paras["N"]

out <- ode(y = start, times = times, func = sir, parms = paras)
out <- as.data.frame(out)
head(out)

library(ggplot2)
library(tidyr)
library(dplyr)

out %>%  
  pivot_longer(-time, names_to = "compartment", values_to = "proportion") |>
  ggplot(aes(time * 365, proportion, colour = compartment)) +
  geom_line(linewidth = 1) +
  labs(x = "Day", y = "Proportion of population", colour = NULL) +
  theme_minimal()

# Find the peak of the infectious curve
peak <- out %>%
  slice_max(I, n = 1) %>%
  mutate(day = time * 365)

peak   # prints the peak row

library(deSolve)
library(ggplot2)
library(tidyr)
library(dplyr)

R0 <- unname(paras["R0"])

# R_E runs from 0 to 4, the fractions from 0 to 1.
# Map the R_E range (-0.5 to 4.5) onto the 0–1 axis, as in the base-R plot
to_frac <- function(re) (re + 0.5) / 5

plot_df <- out %>%
  mutate(day = time * 365,
         RE  = R0 * S) %>%
  select(day, S, I, R, RE) %>%
  pivot_longer(-day, names_to = "series", values_to = "value") %>%
  mutate(y      = if_else(series == "RE", to_frac(value), value),
         series = factor(series, levels = c("S", "I", "R", "RE")))

peak_day <- plot_df %>%
  filter(series == "I") %>%
  slice_max(value, n = 1) %>%
  pull(day)

ggplot(plot_df, aes(day, y, colour = series, linetype = series)) +
  geom_line(aes(linewidth = series)) +
  geom_hline(yintercept = to_frac(1), linetype = "dotted",
             colour = "black", linewidth = 1.2) +                 # bolder R_E = 1 line
  geom_vline(xintercept = peak_day, linetype = "dotted",
             colour = "black", linewidth = 1.2) +                 # bolder peak line
  annotate("label", x = peak_day, y = 0.95,
           label = paste0("Peak: day ", round(peak_day), "\nRE = 1"),
           hjust = -0.05, size = 4, fontface = "bold") +          # bold label text
  scale_y_continuous(name = "Fraction of population", limits = c(0, 1),
                     sec.axis = sec_axis(~ . * 5 - 0.5, name = expression(R[E]),
                                         breaks = 0:4)) +
  scale_colour_manual(values = c(S = "black", I = "red", R = "forestgreen", RE = "black"),
                      labels = c("S", "I", "R", expression(R[E]))) +
  scale_linetype_manual(values = c(S = "solid", I = "solid", R = "solid", RE = "dashed"),
                        labels = c("S", "I", "R", expression(R[E]))) +
  scale_linewidth_manual(values = c(S = 0.8, I = 0.8, R = 0.8, RE = 1.8),   # thicker R_E
                         guide = "none") +
  labs(x = "Day", colour = NULL, linetype = NULL) +
  theme_minimal(base_size = 12)


out %>%
  mutate(day = time * 365, RE = R0 * S) %>%
  filter(RE < 1) %>%
  slice(1) %>%
  select(day, S, I, RE)
