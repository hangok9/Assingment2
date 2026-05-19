#ASSIGNMENT 2 
#QUESTION 1
#Fit the SARS-Cov-2 virus sequence to a Markov chain model, estimating its transition probability matrix and the steady state distribution. 
#Fit also the sequence using the multinomial model and compare both using the BIC statistics. Which model is better? Justify the answer. (2p)
library(seqinr)
library(HMM)
library(ggplot2)
#upload fasta file
seq<-read.fasta(file="/home/clarafontc/Documentos/SMSP/sequence.fasta")
seqcov<- seq[[1]]

#Markov chain model - Order 1 (k=1)
n=length(seqcov)-2; par=48
a<-count(seqcov,2)
matrixcounts<- matrix(a, 4, 4, byrow=TRUE, dimnames = list(c("A","C","G","T"),c("A","C","G","T")))
matrixfreq <-matrixcounts[,]/(matrixcounts[,1]+matrixcounts[,2]+matrixcounts[,3]+matrixcounts[,4])
matrixfreq
BIC1<--2*sum(matrixcounts*log(matrixfreq)) + par*log(n) 
BIC1

#Multinomial model - Order 0 (k=0)
n<-length(seqcov); par=3
c<-count(seqcov,1)
table(seqcov)/length(seqcov) #To see the frequences 
p<-count(seqcov,1,freq=T)
BIC0 <- -2*sum(c*log(p)) + par*log(n)
BIC0

#Markov chain model - Order 2 (k=2)
m=length(seqcov)
n=length(seqcov)-2; par=48
xt=factor(seqcov[3:m])
xt_1<-factor(seqcov[2:(m-1)])
xt_2<-factor(seqcov[1:(m-2)])
c=table(xt_1:xt_2,xt)
p=c[,]/(c[,1]+c[,2]+c[,3]+c[,4])
p
BIC2<--2*sum(c*log(p)) + par*log(n) 
BIC2

#Compare BIC statistics to see which model is better:
BIC0
BIC1
BIC2

#BIC 0 corresponds to the statistics of the model of order 0, and the result is 81124'23. 
#The result for the Markov chain model of order 1 is 80260'65 and for order 2 is 79968'55. 
# Given that the smaller the value of the statistic BIC the better the fit of the model, we can say that the Markov chain model of second order is the model that better fits the data from the SARS-Cov-2 virus sequence.

#Exercise 2 HMM for finding AT-rich GC-rich
#Por si me olvido voy a poner pila prints que son para debugging y visualizacion. habra que borrarlos
at_rich_emission <- c(pa = 0.329, pc = 0.301, pg = 0.159, pt = 0.211)

gc_rich_emission <- c(pa = 0.181, pc = 0.313, pg = 0.307, pt = 0.199)

transition_matrix <- matrix(c(0.9, 0.1, 
                                 0.1, 0.9), 
                               nrow = 2, byrow = TRUE,
                               dimnames = list(c("AT", "GC"), c("AT", "GC")))
print(transition_matrix)
states <- c("GC-rich", "AT-rich")
simbols <- c("a", "c", "g", "t")
transition_matrix_alternative <- matrix(c(0.8, 0.2, 
                                 0.2, 0.8), 
                               nrow = 2, byrow = TRUE,
                               dimnames = list(c("AT", "GC"), c("AT", "GC")))
emission_matrix <- matrix(c(gc_rich_emission, at_rich_emission), 
                          nrow = 2, byrow = TRUE,
                          dimnames = list(states, simbols))
print(transition_matrix_alternative)
start_probabilities <- c(AT = 0.5, GC = 0.5)

#Make a plot to see the change points and count the number of change points as well

hmm2 = initHMM(states,simbols,start_probabilities,transition_matrix,emission_matrix)
path=viterbi(hmm2,seqcov)
print(path)

path_vector <- as.vector(path)
total_puntos <- length(path_vector) 

path_long <- data.frame(
  Row = factor("Sequence"), 
  Colum = 1:total_puntos, 
  Composition = path_vector)



ggplot(path_long, aes(x = Colum, y = Row, fill = Composition)) +
  geom_tile() + 
  scale_fill_manual(values = c("AT-rich" = "#3498db", "GC-rich" = "orange")) + 
  theme_minimal() +
  labs(
    title = "Sequence of hidden states Viterbi Path",
    x = "Position in Sequence (bp)",
    y = "",
    fill = "State"
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank() 
  )

#SI LO QUEREMOS PARA EL DOC LO PONEMOS CON ESTE COMANDO
ggsave("viterbi_path.png", width = 10, height = 3, dpi = 300)

# 1. Convert the vector to 0s (GC-rich) and 1s (AT-rich)
path_numeric <- ifelse(path_vector == "GC-rich", 0, 1)

# 2. Create two vectors: the current one and one shifted by one position
vector_current <- path_numeric[-length(path_numeric)] # Everything except the last element
vector_next <- path_numeric[-1]                       # Everything except the first element

# 3. Sum them up and count how many times it equals exactly 1 (our logic)
sums <- vector_current + vector_next
change_points <- sum(sums == 1)

print(paste("Detected change points:", change_points))

# --- HOW IT WORKS (EXPLANATION) ---
# First I was thinking about doing something with a binary search to find the spots where it changes from AT to GC.
# But then I realized that binary search is mostly for finding a single specific target in sorted data, and here we have a huge sequence of 29k points jumping back and forth. 
# So instead, I came up with this shifting vector idea (also talking with doctor Pere puig). 
# 
# Basically, if GC is 0 and AT is 1, a change point only happens when we have a 0 next to a 1 (0+1=1) or a 1 next to a 0 (1+0=1). 
# If it stays the same, it either gives 0 (0+0) or 2 (1+1).
# By creating 'vector_current' (dropping the last element) and 'vector_next' (dropping the first element), I can align every nucleotide with its immediate neighbor.
# When we sum them up, R does it for all 29k positions instantly without needing a loop. Every time the sum is exactly 1, that's a change point. We just sum all the TRUEs and we get the total number.



#For alternative transitions
hmm21 = initHMM(states,simbols,start_probabilities,transition_matrix_alternative,emission_matrix)
path2=viterbi(hmm21,seqcov)

path_vector2 <- as.vector(path2)
path_numeric2 <- ifelse(path_vector2 == "GC-rich", 0, 1)

vector_current2 <- path_numeric2[-length(path_numeric2)]
vector_next2 <- path_numeric2[-1]                       

sums2 <- vector_current2 + vector_next2
change_points2 <- sum(sums2 == 1)

print(paste("Detected change points alternative:", change_points2))
