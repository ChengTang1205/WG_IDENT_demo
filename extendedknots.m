function  ext = extendedknots(knots,k)

a = zeros(1,k); 
for i = 1:k
    a(i) = -knots(i+1);
end

ext = fliplr(a);