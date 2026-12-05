//==============================================================================
//Example 4-3: Displacements over time in an elastic string
//Explicit scheme
//==============================================================================
clear
//Spatial discretization
dx=0.1;
L=1;
np=L/dx+1;
X=[0:dx:L];
//Temporal discretization
t0=0;
tf=10;
dt=0.1;
nt=tf/dt+1;
Y=[t0:dt:tf];
//Initialization of variables and parameters
FI_Exp=zeros(nt,np);
FI_an=zeros(nt,np);
alpha1=[1.000,-2.022*10^-17,-1.402*10^-18,1.671*10^-17,-2.953*10^-17,...
    -7.555*10^-17,8.292*10^-18,7.922*10^-18,9.899*10^-17,2.347*10^-17];
c=sqrt(1/(dt/dx)^2);
c=1;
d=(c*dt/dx)^2;
//BC (boundary conditions)
FI_Exp(:,1)=0;
FI_Exp(:,np)=0;
//IC (initial conditions)
//Sine function at times 1 and 2 (pulse at the center of the string)
FI_Exp(1,:)=sin(%pi*X/L);
FI_Exp(2,:)=sin(%pi*X/L);
FI_an(1,:)=sin(%pi*X/L);
FI_an(2,:)=sin(%pi*X/L);
//
dp=1*dt;
set(gca(),"auto_clear","off")
gca().grid=[1 1 1]
FI_Exp_graf(1,:)=FI_Exp(1,:);
iit=1;
c=d;
//
h_num = [];
h_an = [];
for it=3:nt
    //Approximate result - explicit scheme
    for ix=2:np-1
        FI_Exp(it,ix)=d*(FI_Exp(it-1,ix+1)-2*FI_Exp(it-1,ix)+FI_Exp(it-1,ix-1))+2*FI_Exp(it-1,ix)-FI_Exp(it-2,ix);
    end
    plot(X,FI_Exp(it,:),'-k')
    if it==3 then h_num=gce(); end        //handle of the numerical curve

    t=t0+dt*it;
    //Exact result
    for i=1:10
        FI_an(it,:)=FI_an(it,:)+alpha1(i)*cos(i*%pi*t)*sin(i*%pi*X);
    end
    plot(X,FI_an(it,:),'.b');
    if it==3 then h_an=gce(); end          //handle of the exact curve
end
//
fs=3;
fontsize=fs;
xlabel('[x/L]');
ylabel("[u/L]");
title('Evolution of the Displacements - Explicit Scheme');
legend([h_num h_an], ["Numerical (explicit scheme)", "Exact solution"], "in_upper_right");
