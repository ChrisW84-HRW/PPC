function R = PCS_multidim(z,s)
%====================================================================
% Pair correlation statistic in the d-dimensional space as in [HKL+19] with
% respect to the "norm"
%
% d(x,y) = max_j abs((x_j-y_j)-round(x_j-y_j))
%
% INPUT%
%   z : N x d matrix
%   s : evaluation point
%
% OUTPUT%
%   R_N(s)
%
% Algorithm:
%
%   1. reorder coordinates according to decreasing one-dimensional pair
%   correlation statistic
%   2. sort according to first coordinate
%   3. duplicate first coordinate (+1)
%   4. sweep line
%   5. filter candidates coordinate by coordinate
%
%====================================================================

[N,d] = size(z);

delta = s/N^(1/d);

%%-------------------------------------------------------------
%% reorder coordinates according to one-dimensional pair correlation
%%-------------------------------------------------------------

for i = 1 : d
    v(i) = PCS_fast(z(:,i), s) * N;
end

[~,perm] = sort(v,'ascend');

z = z(:,perm);

%%-------------------------------------------------------------
%% sort according to first coordinate
%%-------------------------------------------------------------

z = sortrows(z,1);

%%-------------------------------------------------------------
%% duplicate first coordinate
%%-------------------------------------------------------------

zp = z;
zp(:,1) = zp(:,1)+1;

zz = [z;zp];

count = 0;

right = 2;

%%-------------------------------------------------------------
%% sweep
%%-------------------------------------------------------------

for left = 1:N

    x0 = zz(left,1);

    while right<=2*N && zz(right,1)-x0<=delta
        right = right+1;
    end

    if right==left+1
        continue
    end

    %---------------------------------------------
    % candidate indices
    %---------------------------------------------

    cand = (left+1):(right-1);

    %---------------------------------------------
    % successive filtering
    %---------------------------------------------

    for j = 2:d

        if isempty(cand)
            break
        end

        diff = zz(cand,j)-zz(left,j);

        diff = abs(diff-round(diff));

        cand = cand(diff<=delta);

    end

    count = count + numel(cand);

end

R = 2*count/N;

end
