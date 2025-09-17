function [Ldahad,coefchad] = groupSP(r,k,F,ut)

M = r;% r is the number of basis function, which is M in the Algorithm 1
b = ut; % denote b=DtU (the approximated time derivatives) 
[rownumbF,colnumbF] = size(F); % size of the feature matrix 
K = colnumbF/M; % K groups

g = zeros(rownumbF,K);  % zeros(rownumbF,colnumbF);

for i = 1:K % 一个个group分，每个group的column的size是r
    g(:,i) = F(:,(i-1)*M+1:i*M)*((F(:,(i-1)*M+1:i*M)'*F(:,(i-1)*M+1:i*M))\(F(:,(i-1)*M+1:i*M)'*b)); % ^(-1) 比 \ 计算要慢很多  % b_{i}
    g(:,i) = g(:,i)/norm(g(:,i),2);
end

G0 = g; % size is JN * K 

cor = abs(b'*G0); % correlation （b的size是JN*1；而G的size是JN*K），那么这时候 cor的size是1*K          

[cor_sort, cor_index] = sort(cor,'descend');
Lda = cor_index(1:k);  % k indices corresponding to the largest magnitude entries;    --    line 2
Ldahad = Lda;

Zn = reshape(1:K*M,[M K]); % (MATLAB column-major order) building a matrix with M rows and K columns 
Zntranspose = Zn'; % Taking the transpose of the matrix Zn, to get the correct matrix with size K rows and M columns
B = Zntranspose(Lda,:); % each row of the Zntranspose matrix represents indices of one group. Choose the k groups with the indices Lda
B = B';
B = B(:); % list all of the elements of k groups into a vector with size [kM,1]
F_Lda = F(:,B); % choose the corresponding k groups from F

coe = (F_Lda'*F_Lda)\(F_Lda'*b); % coefficient
coefchad = coe;
res = b-F_Lda*coe; % residule      ---     line3
bres = norm(res); % norm of the residule

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if (bres < 1e-12)  
    return
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% step 1

itermax = 200;
ISDISP = 1;

for iter = 1:itermax 
    
    bres_old=bres;
    g = zeros(rownumbF,K);  % zeros(rownumbF,colnumbF);
    
    for i = 1:K % 一个个group分，每个group的column的size是r   %% 下面那个b是新改的 8/22  % 8/24 又改回来了
        g(:,i) = F(:,(i-1)*M+1:i*M)*((F(:,(i-1)*M+1:i*M)'*F(:,(i-1)*M+1:i*M))\(F(:,(i-1)*M+1:i*M)'*res)); % ^(-1) 比 \ 计算要慢很多
        g(:,i) = g(:,i)/norm(g(:,i),2);
    end
    
    cor = abs(res'*g);

    %cor(Lda)=0;  
    [cor_sort, cor_index1] = sort(cor,'descend');



    Sga = union(Lda,cor_index1(1:k)); % union of two array - max 2k groups         -----  line5
    %% step 2
    v = zeros(1,K);

    Zn = reshape(1:K*M,[M K]); % (MATLAB column-major order) building a matrix with M rows and K columns 
    Zntranspose = Zn'; % Taking the transpose of the matrix Zn, to get the correct matrix with size K rows and M columns
    B_SgaV  = Zntranspose(Sga,:); % each row of the Zntranspose matrix represents indices of one group. Choose the k groups with the indices Lda
    B_SgaVtranspose = B_SgaV';
    B_SgaVlist = B_SgaVtranspose(:); % list all of the elements of k groups into a vector with size [kM,1]
%     zero_SgaV = zeros(rownumbF,colnumbF);
    F_SgaV = F(:,B_SgaVlist); % choose the corresponding k groups from F
%     zero_SgaV(:,B_SgaV)=F_SgaV;

    coe_SgaV = (F_SgaV'*F_SgaV)\(F_SgaV'*b);  % GPSP Alg2-line6
%     coe_SgaV = (zero_SgaV'*zero_SgaV)\(zero_SgaV'*b); % coefficient % warning singular matrix
    coe_SgaV = coe_SgaV';

    bb=1;
    for j = Sga
        c = coe_SgaV(:,(bb-1)*M+1:bb*M);%%%%%
        v(:,j) = norm(F(:,(j-1)*M+1:j*M)*c',2);
        bb=bb+1;
    end

    [v_sort, v_index] = sort( abs(v) ,'descend');
    Lda = v_index(1:k); % k indices corresponding to the largest elements of v    ---  line 7
    




    Zn = reshape(1:K*M,[M K]); % (MATLAB column-major order) building a matrix with M rows and K columns 
    Zntranspose = Zn'; % Taking the transpose of the matrix Zn, to get the correct matrix with size K rows and M columns
    B_SgaV = Zntranspose(Lda,:); % each row of the Zntranspose matrix represents indices of one group. Choose the k groups with the indices Lda
    B_SgaV = B_SgaV';
    B_SgaV = B_SgaV(:); % list all of the elements of k groups into a vector with size [kM,1]
    F_SgaV = F(:,B_SgaV); % choose the corresponding k groups from F
    


   if(ISDISP); display(sort(Lda)); end



    coe_SgaV = (F_SgaV'*F_SgaV)\(F_SgaV'*b); % coefficient
    res = b-F_SgaV*coe_SgaV; % residule
    bres = norm(res,2);
    
%    Ldahad = Lda;  
    
%     Zn = reshape(1:K*M,[M K]); % (MATLAB column-major order) building a matrix with M rows and K columns 
%     Zntranspose = Zn'; % Taking the transpose of the matrix Zn, to get the correct matrix with size K rows and M columns
%     B = Zntranspose(Lda,:); % each row of the Zntranspose matrix represents indices of one group. Choose the k groups with the indices Lda
%     B = B';
%     B = B(:); % list all of the elements of k groups into a vector with size [kM,1]
%     F_Lda = F(:,B); % choose the corresponding k groups from F
%     coefc = (F_Lda'*F_Lda)\(F_Lda'*b); % coefficient
    if ( bres/bres_old >= 1 || bres < 1e-12) % or
           return
           sprintf('HIIIIIIIIIIIIIIIIIIIIIIIIIIIII')

    end
    Ldahad=Lda;
    coefchad=coe_SgaV;
end

% c 要k对应的coefficient K*1， 选 k*1

% B-spline basis














