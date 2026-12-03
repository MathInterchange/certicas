# Candidate-only integration of the defining dilogarithm differential. The
# kernel's exact identity and chart audit are independent of this finite grade.
function candidate_dilog(z)
    iszero(imag(z)) && real(z)>=1 && error("dilogarithm cut")
    density(t) = iszero(t) ? z : -log1p(-z*t)/t
    function quadrature(a,b,fa,fm,fb,whole,tolerance,depth)
        m=(a+b)/2
        fl,fr=density((a+m)/2),density((m+b)/2)
        left=(m-a)*(fa+4fl+fm)/6
        right=(b-m)*(fm+4fr+fb)/6
        delta=left+right-whole
        abs(delta)<=15*tolerance && return left+right+delta/15
        depth>0 || error("dilogarithm quadrature exceeded its depth budget")
        quadrature(a,m,fa,fl,fm,left,tolerance/2,depth-1)+quadrature(m,b,fm,fr,fb,right,tolerance/2,depth-1)
    end
    first, middle, last = density(0.0), density(0.5), density(1.0)
    quadrature(0.0,1.0,first,middle,last,(first+4middle+last)/6,2e-13,24)
end
