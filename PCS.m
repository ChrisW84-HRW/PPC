function R = PCS(z,s,alpha)
%=============================================================
% Pair correlation staitistic in dimension 1 
%
% INPUT
%   z : Nx1 matrix, entries in [0,1)
%   s : evaluation point
%   d : parameter of the weak pair correlation statistic 
%       (d=1 if not set by user)
%
% OUTPUT
%   R_N(s)
%
%=============================================================

    if ~exist('d','var')
        alpha = 1;
    end

    N = length(z);
    delta = s/(N^(alpha));
    out = 0;

    %%------------------------------------------------------------
    %% sort elements
    %%------------------------------------------------------------

    z = sort(z);
    distance = 1;

    %%------------------------------------------------------------
    %% move left pointer
    %%------------------------------------------------------------   
    for i = 1 : N
        done = 0;
        %%------------------------------------------------------------
        %% move right pointer
        %%------------------------------------------------------------
        for j = i+distance : N
            if z(j)-z(i) > delta
                distance = j - 1 - i;
                out = out + distance;
                done = 1;
                distance = distance - 1;
                break;
            end
        end
        %%------------------------------------------------------------
        %% end if the right end is reached
        %%------------------------------------------------------------
        if done == 0
            distance = N - i;
            out = out + distance*(distance+1)/2;
            break;
        end
    end

    R = 2*out / N^(2-alpha);

end