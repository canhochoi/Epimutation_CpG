loss_fun <- function(slopes, xy) {
  # Compute the first term
  tr1 <- xy[,2] * slopes[1]
  loss1 <- (tr1 - xy[,1])^2
  
  # Compute the second term
  #slops[2] is the inverse of 2nd slope 
  tr2 <- xy[,1] * slopes[2]
  loss2 <- (tr2 - xy[,2])^2
  
  # Apply the exponential function with the condition
  r1 <- exp(-pmin(loss1, 60) / 0.1)
  r2 <- exp(-pmin(loss2, 60) / 0.1)
  
  # Stack the results
  #stacked_r <- cbind(r1, r2)
  
  # Compute the logsumexp
  # logsumexp <- function(x) {
  #   max_x <- max(x)
  #   return(max_x + log(sum(exp(x - max_x))))
  # }
  
  #result <- -sum(apply(stacked_r, 1, logsumexp))
  
  return( -sum(r1 + r2))
}

# Example usage
# xy <- matrix(c(1, 2, 3, 4, 5, 6), ncol=2, byrow=TRUE)
# slopes <- c(0.5, 0.3)
# loss_fun(slopes, xy)

library(torch)

xy <- met_tab
slopes <- c(1,1)
loss_fun(slopes, xy)

opt <- optim_adam(model$parameters)

train_x <- torch_randn(100, 1)
train_y <- torch_randn(100, 1)

loss <- nnf_mse_loss(model(train_x), train_y)
loss$backward()
opt$step()

# Convert data to torch tensors
x <- met_tab$meth
y <- met_tab$unmeth

# 
model <- nn_module(
  initialize = function() {
    self$linear <- nn_linear(1, 1)
  },
  forward = function(x) {
    torch_mm(x, self$w) + self$b    
  }
)

dense <- nn_module(
  clasname = "dense",
  # the initialize function tuns whenever we instantiate the model
  initialize = function() {
    
    # just for you to see when this function is called
    cat("Calling initialize!")
    
    # we use nn_parameter to indicate that those tensors are special
    # and should be treated as parameters by `nn_module`.
    self$w <- nn_parameter(torch_tensor(1))
    self$w2 <- nn_parameter(torch_tensor(1))
    

  },
  # this function is called whenever we call our model on input.
  forward = function(x) {
    cat("Calling forward!")
    return(list(x*self$w, x*self$w2))
    
  }
)

model <- dense()
model$parameters
opt <- optim_adam(model$parameters)

x <- met_tab$meth
y <- met_tab$unmeth

x <- x/max(x)
y <- y/max(y)

xy <- cbind(x,y)
x_tensor <- torch_tensor(matrix(x, ncol = 1), dtype = torch_float())
y_tensor <- torch_tensor(matrix(y, ncol = 1), dtype = torch_float())

y_pred <- model(x_tensor)



loss_fun <- function(y_pred, xy) {
  # Compute the first term
  # tr1 <- xy[,2] * slopes[1]
  tr1 <- y_pred[[1]]
  tr2 <- y_pred[[2]]
  loss1 <- (tr1[,1] - xy[,1])^2
  
  # Compute the second term
  #slops[2] is the inverse of 2nd slope 
  #tr2 <- xy[,1] * slopes[2]
  loss2 <- (tr2[,1] - xy[,2])^2
  
  # Apply the exponential function with the condition
  loss1[loss1 >= 60] <- 60
  loss2[loss2 >= 60] <- 60
  r1 <- exp(-(loss1) / 0.1)
  r2 <- exp(-(loss2) / 0.1)
  
  # Stack the results
  #stacked_r <- cbind(r1, r2)
  
  # Compute the logsumexp
  # logsumexp <- function(x) {
  #   max_x <- max(x)
  #   return(max_x + log(sum(exp(x - max_x))))
  # }
  
  #result <- -sum(apply(stacked_r, 1, logsumexp))
  
  return( -sum(r1 + r2))
}

loss_fun(y_pred, xy)



# Instantiate the model
# net <- model()

# Define the optimizer
opt <- optim_adam(as.list(slopes))


# Training loop
num_epochs <- 1000
for (epoch in 1:num_epochs) {
  # Zero the gradients
  opt$zero_grad()
  
  # Forward pass
  y_pred <- model(x_tensor)
  
  
  # Compute the custom loss
  loss <- loss_fun(y_pred, xy)
  
  # Backward pass
  loss$backward()
  
  # Update the weights
  optimizer$step()
  
  # Print the loss every 100 epochs
  if (epoch %% 100 == 0) {
    cat("Epoch:", epoch, "Loss:", loss$item(), "\n")
  }
}