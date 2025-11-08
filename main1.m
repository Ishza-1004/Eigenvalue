clc;clear all; close all;
%syms alpha beta 
alpha=1;beta=-1;

A = [ 0      0    1 0;
      0      0    0 1;
      alpha  0    0 2;
      0     beta -2 0];


[v,Lamda] = eig(A)
% pretty(Lamda)