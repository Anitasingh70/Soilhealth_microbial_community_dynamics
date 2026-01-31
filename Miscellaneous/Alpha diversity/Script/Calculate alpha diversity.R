alpha <- read.csv(
  "/home/student7/Documents/AnitaSingh/alpha_diversity1_indices.csv",
  row.names = 1,
  check.names = FALSE
)
head(alpha)

alpha$Group_main <- sub("_[0-9]+$", "", alpha$Group)
head(alpha[, c("Group", "Group_main")])

se <- function(x) {
  sd(x, na.rm = TRUE) / sqrt(length(na.omit(x)))
}
library(dplyr)

alpha_summary <- alpha %>%
  group_by(Group_main) %>%
  summarise(
    across(
      c(Observed, Chao1, ACE, Shannon, Simpson, InvSimpson, Fisher, Pielou),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        se   = ~sd(.x, na.rm = TRUE) / sqrt(n())
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )
View(alpha_summary)
write.csv(
  alpha_summary,
  "alpha_diversity_mean_SE.csv",
  row.names = FALSE
)
