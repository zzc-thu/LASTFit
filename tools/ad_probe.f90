subroutine ad_probe(x,y,n)
implicit none
integer,intent(in)::n
real(8),intent(inout)::x(n)
real(8),intent(out)::y(n)
external sf_exchange
call sf_exchange(x,n)
y=x*x
end subroutine
