
exponential_func <- function(intercept = 2, rate=.02){ 
  time <- seq(0, 80, by=0.1)
  exponential_func<- ifelse(intercept*exp(rate*time)<25, intercept*exp(rate*time), 25) 
  data <- data.frame(time, exponential_func)
  return(data)}

# Combine into a dataframe


# Plot using ggplot2
ggplot(data=exponential_func(rate = .04), aes(x=time, y=exponential_func)) +
  geom_line() +
  labs(title="Exponential Function over Time",
       x="Time",
       y="Exponential Value") +
  theme_minimal()
# spline prediction
predict(smooth.spline(x = c(0, 6,12, 18, 24), y = c(2.5,5,10,15, 20)), x = c(5, 8, 14, 16, 19))
