clc
clear all
close all

n = 20;
eigenvalues = randi([-100, 100], 1, n);
Q = orth(randn(n));
D = diag(eigenvalues);
B = Q * D * Q';
%A = [5 2 3 6;3 7 5 4; 2 5 8 2;3 2 0 1];
% A = rand(10);
%A= hilb(20);
% B = A*A';
display(cond(B));
N = 3;
correct_eigs = abs(eigs(B,N,'smallestabs'));
% disp(correct_eigs);
% display(eig(B));


[U,eigsD] = smallest_with_deflation(B,N);
def_eigs = sort(diag(eigsD),"ascend");
% display(def_eigs)

figure
hold on
plot(def_eigs)
plot(correct_eigs)
titleString = sprintf('Comparing %d eigenvalues (eigs and deflation) Condition number=%d',N,cond(B));
title(titleString);