syms xf xm xh r theta k1 k2 k3 R1 R2 R3 m g
r1=sqrt(xf^2+r^2-2*xf*r*sin(theta));
r2=sqrt(xm^2+r^2-2*xm*r*sin(theta));
r3=sqrt(xh^2+r^2+2*xh*r*sin(theta));
V= m*g*r*cos(theta)+1/2*k1*(R1-r1)^2+ 1/2*k2*(R2-r2)^2+1/2*k3*(R3-r3)^2;
rdiff1=diff(V,r,1);
rdiff2=diff(V,r,2);
thetadiff2=diff(V,theta,2);
thetadiff1=diff(V,theta,1);
mixdiff=diff(rdiff1,theta,1);
tayr1=taylor(rdiff1,theta,0,'Order',1);
tayr2=taylor(rdiff2,theta,0,'Order',1);
tayt2=taylor(thetadiff2,theta,0,'Order',1);
taym2=taylor(mixdiff,theta,0,'Order',1);
tayt1=taylor(thetadiff1,theta,0,'Order',1);