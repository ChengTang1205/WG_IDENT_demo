function [corners] = findcornerpts(U_obs,xs) % k^*

if size(U_obs,1) == 1
    dim = 1;
else
    dims = size(U_obs);
    dim = length(dims);
end

corners = cell(dim,1);
for d=1:dim
    if dim ==1
        shift = [1 2];
    else
        shift = circshift(1:dim,1-d);
        dim_perm = dims(shift);
    end
    
    x = xs{d}(:);
    L = length(x);
    wn = ((0:L-1)-floor(L/2))'*(2*pi)/range(x);
    xx = wn(1:ceil(end/2));
    NN = length(xx);
    Ufft = abs(fftshift(fft(permute(U_obs,shift))));
    if dim>2
        Ufft = reshape(Ufft,[L,prod(dim_perm(2:end))]);
        
    end
    if dim > 1
        Ufft = mean(Ufft,2);
    end
    if dim == 1
        Ufft = Ufft';
    end
    Ufft = cumsum(Ufft);
    
    Ufft = Ufft(1:ceil(L/2),:);
    errs = zeros(NN-6,1);
    for k=4:NN-3
        subinds1 = 1:k;
        subinds2 = k:NN;
        Ufft_av1 = Ufft(subinds1);
        Ufft_av2 = Ufft(subinds2);
        m1 = range(Ufft_av1)/range(xx(subinds1));
        m2 = range(Ufft_av2)/range(xx(subinds2));
        L1 = min(Ufft_av1)+m1*(xx(subinds1)-xx(1));
        L2 = max(Ufft_av2)+m2*(xx(subinds2)-xx(end));
        errs(k-3) = sqrt(sum(((L1-Ufft_av1)./Ufft_av1).^2) + sum(((L2-Ufft_av2)./Ufft_av2).^2)); % relative l2
    end
    [~,tstarind] = min(errs);  % min error
    tstar = -xx(tstarind);
    corners{d} = [tstar (NN-tstarind-3) ];
end
end