function [matrixa] = bsplinebasis_knotsmatrix(k, numbofknots, allknot)

matrixa = zeros(k+1+1,numbofknots);

for i = 0:k+1
    matrixa(i+1,:) = allknot(i+1:i+numbofknots);
end
