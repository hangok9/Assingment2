#ASSIGNMENT 2 
#QUESTION 1
#Fit the SARS-Cov-2 virus sequence to a Markov chain model, estimating its transition probability matrix and the steady state distribution. 
#Fit also the sequence using the multinomial model and compare both using the BIC statistics. Which model is better? Justify the answer. (2p)
library(seqinr)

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

