#ASSIGNMENT 2 
#QUESTION 1
#Fit the SARS-Cov-2 virus sequence to a Markov chain model, estimating its transition probability matrix and the steady state distribution. 
#Fit also the sequence using the multinomial model and compare both using the BIC statistics. Which model is better? Justify the answer. (2p)
library(seqinr)

#a) Markov chain model 
#first we upload the fasta file
seq<-read.fasta(file="/home/clarafontc/Documentos/SMSP/sequence.fasta")
seqcov<- seq[[1]]

#Use seqinr to apply the Markov chain model
a<- count(seqcov,2)

#Transition Probability Matrix and Steady State Distribution:
print(matrixcounts)
freqmatrix <- matrixcounts[,]/(matrixcounts[,1]+matrixcounts[,2]+matrixcounts[,3]+matrixcounts[,4])
print(freqmatrix) #check whether the matrix is correct or not

#Second order Markov Model (no sé si s'ha de fer)
m=length(seqcov)
xt=factor(seqcov[3:m])
xt_1<-factor(seqcov[2:(m-1)])
xt_2<-factor(seqcov[1:(m-2)])
n=length(seqcov)-2; par=48
c=table(xt_1:xt_2,xt)
p=c[,]/(c[,1]+c[,2]+c[,3]+c[,4])
BIC=-2*sum(c*log(p)) + par*log(n)  
p
BIC

#Comparing models (no entenc el valor que dona i tal)
n=length(seqcov); par=3
c<-count(seqcov,1)
p<-count(seqcov,1,freq=T)
BIC<--2*sum(c*log(p)) + par*log(n)  
BIC


#el que hi ha després d'aquí crec que és per multinomial model, no per markov però de moment no borrar-ho
length(seqcov)
counts <- table(seqcov)
print(counts)

frequences <- counts/length(seqcov)
print(frequences)

#use of seqinr to see the GC content
GC(seqcov)

#number of occurrences of dinucleotides
count(seqcov, 2)

rho(seqcov)
