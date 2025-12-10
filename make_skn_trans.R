# Load required packages
library(sn)        # For skew-normal distribution
library(ggplot2)   # For plotting
library(dplyr)     # For tidy data handling

# --- Define skew-normal distributions ---
# X1 ~ SN(ξ=0, ω=1, α=11/sqrt(389))
# X2 ~ SN(ξ=1, ω=2, α=43/sqrt(191))

X1_cdf <- function(x) psn(x, xi = 0, omega = 1, alpha = 11 / sqrt(389))
X2_cdf <- function(x) psn(x, xi = 1, omega = 2, alpha = 43 / sqrt(191))

# --- Define transformation (logit) ---
logit <- function(u) log(u / (1 - u))

# --- Generate evaluation grid for u ∈ (0,1) ---
u_vals <- seq(0.001, 0.999, length.out = 500)   # avoid 0 and 1

# Compute transformed CDF values
df <- tibble(
  u = rep(u_vals, 2),
  distribution = rep(c("X1", "X2"), each = length(u_vals)),
  value = c(X1_cdf(logit(u_vals)), X2_cdf(logit(u_vals)))
)

# --- Plot with frame instead of grid ---
ggplot(df, aes(x = u, y = value, color = distribution, linetype = distribution)) +
  geom_line(size = 1) +
  scale_color_manual(values = c("X1" = "red", "X2" = "blue")) +
  scale_linetype_manual(values = c("X1" = "solid", "X2" = "dashed")) +
  labs(
    x = expression(bold(u)),
    y = expression(bold(F(logit(u))))
  ) +
  theme_classic(base_size = 14) +   # no gridlines, classic axes
  theme(
    legend.position = c(0.1, 0.9),
    legend.title = element_blank(),
    legend.background = element_rect(fill = "transparent"),
    axis.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2)  # add frame
  )
