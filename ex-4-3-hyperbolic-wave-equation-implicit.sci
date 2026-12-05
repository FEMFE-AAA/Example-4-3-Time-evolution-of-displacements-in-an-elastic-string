//==============================================================================
//Example 4-3: Displacements over time in an elastic string
//Implicit scheme
//==============================================================================
clear
//Spatial discretization
dx=0.01;
L=1;
np=L/dx+1;
X=[0:dx:L];
//Temporal discretization
t0=0;
tf=1;
dt=0.1;
nt=tf/dt+1;
Y=[t0:dt:tf];
//Initialization of variables and parameters
FI_Imp=zeros(nt,np);
FI_an=zeros(nt,np);
alpha1=[1.000,-2.022*10^-17,-1.402*10^-18,1.671*10^-17,-2.953*10^-17,...
    -7.555*10^-17,8.292*10^-18,7.922*10^-18,9.899*10^-17,2.347*10^-17];
c=sqrt(1/(dt/dx)^2);
c=1;
d=(c*dt/dx)^2;

//BC (boundary conditions)
FI_Imp(:,1)=0;
FI_Imp(:,np)=0;
//IC (initial conditions)
//Sine function at times 1 and 2 (pulse at the center of the string)
FI_Imp(1,:)=sin(%pi*X/L);
FI_Imp(2,:)=sin(%pi*X/L);
//Exact result - initial times
FI_an(1,:)=sin(%pi*X/L);
FI_an(2,:)=sin(%pi*X/L);
//
dp=10*dt;
set(gca(),"auto_clear","off")
gca().grid=[1 1 1]
alpha=sqrt(d); //dx/dt;
//System of equations
M=zeros(np-2,np-2);
F=zeros(np-2);
M(1,1:2)=[(1+2*alpha^2) -alpha^2];
M(np-2,np-3:np-2)=[-alpha^2 (1+2*alpha^2)];
for i=2:np-3
    M(i,i-1:i+1)=[-alpha^2 (1+2*alpha^2) -alpha^2];
end
//Inverse of the system matrix
inv_M=M^-1;
//
_num = [];
h_an = [];
for it=3:nt
    //Approximate result - implicit scheme
    for i=2:np-1
        F(i-1)=2*FI_Imp(it-1,i)-FI_Imp(it-2,i);
    end
    FI_Imp(it,2:np-1)=F'*inv_M;
    plot(X,FI_Imp(it,:),'-k')
    if it==3 then h_num=gce(); end        //handle of the numerical curve
    t=t0+dt*it;
    for i=1:10
        FI_an(it,:)=FI_an(it,:)+alpha1(i)*cos(i*%pi*t)*sin(i*%pi*X);
    end
    plot(X,FI_an(it,:),'.b');
    if it==3 then h_an=gce(); end          //handle of the exact curve
end
plot(X,FI_an(1,:),'.b');
plot(X,FI_an(2,:),'.b');
//
gca().grid=[1 1 1]
fs=3;
fontsize=fs;
xlabel('[x/L]');
ylabel('[u/L]');
title('Evolution of the Displacements - Implicit Scheme (dt = 0.1 s)');
legend([h_num h_an], ["Numerical (implicit scheme)", "Exact solution"], "in_upper_right");

