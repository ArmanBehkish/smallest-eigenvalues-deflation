function [U,smallesteigs] = smallest_with_deflation(B,N,nmax,tol)


if nargin == 0
    nmax = 1000;
    tol = 1e-16;
    %Number of smallest eigenvalues
    N=3;
    %A = [1 2 3 4 5; 5 6 7 8 9; 6 7 8 9 0];
    A = rand(10);
    %A = gallery('randsvd',200, 2);
    B = A'*A;
    x0 = rand (size(B,2) ,1);

elseif nargin == 1
    nmax = 1000;
    tol = 1e-16;
    N=3;
    x0 = rand (size(B,2) ,1);

elseif nargin == 2
    nmax = 1000;
    tol = 1e-16;
    x0 = rand (size(B,2) ,1);

elseif nargin == 3
    nmax = 1000;
    tol = 1e-16;
    x0 = rand (size(B,2) ,1);

end

[n,m]= size(B);
if n ~= m
    error ('Only for square matrices'); 
end


smallesteigs = [];
U = [];
org_matrix = B;
largest = power_method(B,1.0e-16);
t = 2*largest^2;

for counter = 1:N

    % constructing tI-A^2
    Shifted_M = t * eye(size(B)) - B*B;
    
    lambda = power_method(Shifted_M,1.0e-15);
    
    lambda_smallest = sqrt(t-abs(lambda));
    smallesteigs = [smallesteigs,real(lambda_smallest)];
    
    % getting the closest eigenvalue,eigenvector of the original matrix
    [~,v_smallest_org,~] = inverse_power_shift(org_matrix,lambda_smallest);
    [lambda_smallest_org,v_smallest,~] = inverse_power_shift(B,lambda_smallest);
   
    
   
    U = [U';real(v_smallest_org)']';
     
    v_1 = v_smallest;
    
    i = min(find(abs(v_1) == max(abs(v_1))));
    
    %deflating the matrix B
    
    if(i ~= 1)
        C(1:i-1, 1:i-1) = B(1:i-1,1:i-1)-v_1(1:i-1)/v_1(i)*B(i,1:i-1);
        if(i ~= n)
            C(i:n-1,1:i-1) = B(i+1:n,1:i-1)-v_1(i+1:n)/v_1(i)*B(i,1:i-1);
            C(1:i-1,i:n-1) = B(1:i-1,i+1:n)-v_1(1:i-1)/v_1(i)*B(i,i+1:n);
        end
    end
    if(i ~= n)
        C(i:n-1,i:n-1) = B(i+1:n,i+1:n)-v_1(i+1:n)/v_1(i)*B(i,i+1:n);
    end
    
    
    B = C;
    C = [];
    n = size(B);
    % display(n)
end

smallesteigs = diag(smallesteigs);

end
