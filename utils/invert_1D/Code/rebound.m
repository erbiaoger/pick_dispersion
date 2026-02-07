function mRb = rebound(m,Bounds)
n = length(m);
for i=1:n
    if m(i)<Bounds(i,1)
        m(i) = Bounds(i,1);
    end
    
    if m(i)>Bounds(i,2)
        m(i) = Bounds(i,2);
    end
end
mRb = m;
end

