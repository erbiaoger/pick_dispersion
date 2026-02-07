function d = calcHTMatrixDet(x)

global mode_base
f = mode_base(1);
[~,n] = size(mode_base);
n=floor(n/4+0.1);
VS = mode_base(2:n+1);
h = mode_base(n+2:2*n);
H = [h 0];
VP = mode_base(2*n+1:3*n);
den = mode_base(3*n+1:4*n);
QQ=50;
x = x*(1+1/(pi*QQ)*log(f)-1i/(2*QQ));
ko = 2*pi*f/x;
U = [0 0 1 0;0 0 0 1];
mu = den.*VS.*VS;
t = 2-(x*x)./(VS.*VS);
r = zeros(1,n);
s = zeros(1,n);
for i=1:n
    if x<VS(i) || x<VP(i)
        r(i) = sqrt(1-x*x/(VP(i)*VP(i)));
        s(i) = sqrt(1-x*x/(VS(i)*VS(i)));
    elseif x>VS(i) || x>VP(i)
        r(i) = sqrt(x*x/(VP(i)*VP(i))-1)*1i;
        s(i) = sqrt(x*x/(VS(i)*VS(i))-1)*1i;
    end
end
Mi = zeros(4,4);
Pi = zeros(4,4);

Xi = U;
for i=1:n-1
    Mi = [1 0 0 0;0 1 0 0;0 0 mu(i) 0; 0 0 0 mu(i)];
    Pi = [1 1 s(i) -s(i); r(i) -r(i) 1 1;2*r(i) -2*r(i) t(i) t(i);t(i) t(i) 2*s(i) -2*s(i)];
    Qi = Mi*Pi;
    Ri = abs(exp(0.5*ko*abs((r(i)+s(i))*H(i))));
    Ei = [exp(ko*r(i)*H(i)) 0 0 0;0 exp(-ko*r(i)*H(i)) 0 0;0 0 exp(ko*s(i)*H(i)) 0;0 0 0 exp(-ko*s(i)*H(i))];
    Ei = Ei./Ri;
    Ti = Qi*Ei*inv(Qi);
    Xi = Xi*Ti;
end
i = n;
V=[1 s(i);r(i) 1;2*mu(i)*r(i) mu(i)*r(i);mu(i)*t(i) 2*mu(i)*s(i)];
D = Xi*V;
d = D(1,1)*D(2,2)-D(1,2)*D(2,1);
d = real(d);



end

