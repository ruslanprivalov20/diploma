install.packages("TDA", dependencies=TRUE)
install.packages("fda.usc")
library(TDA)
library(graphics)
library(reshape)
library(Matrix)
library(plyr)
library(gdata)
library(Kendall)

data = read.csv('../data.csv', header=T, sep=',')

dataset = matrix(0, nrow(data), 4)

for(i in 2:nrow(data)) {
    for(j in 2:ncol(data)) {
        dataset[i,j-1] = log(data[i,j] / data[i-1,j])
    }
}

calc_norms <- function(dataset, window_size = 50)
{
    norms <- matrix(0, nrow(data), 2)
    maxdimension <- 1

    for(i in window_size: (nrow(dataset))) {
        idx2 = i
        idx1 = i - window_size + 1
        window = dataset[idx1:idx2,]
        DiagRips <- ripsDiag(X = window, maxdimension, 0.05, library = "GUDHI",
                             dist = "euclidean", location = FALSE, printProgress = FALSE)
        tseq = seq(0, 0.05, length = nrow(data))
        Land = landscape(DiagRips[["diagram"]], dimension = 1, KK = 1, tseq)
        norms[i,1] = norm.fdata(fdata(Land, tseq), lp = 1)
        norms[i,2] = norm.fdata(fdata(Land, tseq), lp = 2)
    }

    return(norms)
}

to_timeseries <- function(data, starting_year, starting_date)
{
    passage_matrix_1 <- cbind(t(matrix(c(data, c(0, 0, 0, 0)), nrow = 5)), 0, 0)
    passage_1 <- as.numeric(unmatch(x = passage_matrix_1, y = byrow = T))
    passage_1 <- passage_1[1:(length(passage_1) - 6)]
    timeseries_1 = ts(passage_1, frequency = 365, start = c(starting_year, as.numeric(format(as.Date(starting_date), "%j"))))
    return(timeseries_1)
}

plot_norms <- function(norms, starting_year, starting_date, ending_date)
{
    idx1 = which(data$Date == starting_date)[1]
    idx2 = which(data$Date == ending_date)[1]

    ts_norm1 = norms[idx1:idx2, 1]
    ts_norm2 = norms[idx1:idx2, 2]

    ts_norm1_normalized = (ts_norm1 - mean(ts_norm1)) / var(ts_norm1)
    ts_norm1_normalized = ts_norm1 / 12

    timeseries_1 = to_timeseries(ts_norm1_normalized, starting_year, starting_date)
    timeseries_2 = to_timeseries(ts_norm2, starting_year, starting_date)

    plot(timeseries_1[timeseries_1 > 0], axes = FALSE, type = "l", col = "red")
    lines(timeseries_2[timeseries_2 > 0], axes = FALSE, type = "l", col = "blue")

    date <- seq(from = as.Date(starting_date), by = 1, length.out = length(timeseries_1))
    axis(1, at = 1:length(timeseries_1[timeseries_1 > 0]), labels = date[timeseries_1 > 0])

    # Red - L1, Blue - L2
}
