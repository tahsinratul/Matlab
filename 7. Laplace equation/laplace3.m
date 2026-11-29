% Approximate the solution of the Laplace equation
%
% d^2u/dx^2 + d^2u/dy^2 = 0,   0 < x < 1,  0 < y < 1
%
% subject to the conditions
% u(x,0) = 10   and   u(x,1) = 0,   0 <= x <= 1
% u(0,y) = 0    and   u(1,y) = 0,   0 <= y <= 1
%
% using the finite difference algorithm.

function laplace3
clc
clf
clear all
a=0;
b=1;
c=0;
d=1;
n=9;
m=9;
u=zeros(n,m);
x=linspace(a,b,n);
y=linspace(c,d,m);
for i=1:n
    u(i,1)=10;      % y = 0
    u(i,m)=0;       % y = 1
end
for j=2:m-1
    u(1,j)=0;       % x = 0
    u(n,j)=0;       % x = 1
end
for i=1:n
    for j=1:m
        t(i,j)=0.0001;
    end
end
for k=1:1000
    temp1=u';
    for i=2:n-1
        for j=2:m-1
            u(i,j)=(u(i+1,j)+u(i-1,j)+u(i,j+1)+u(i,j-1))/4;
        end
    end
    temp2=u';
    if (abs(temp1-temp2)<t)
        u'
        k
        break;
    end
end
figure(1)
surfc(u');
colorbar
grid on
xlabel('x-axis');
ylabel('y-axis');
zlabel('u(x,y)');
title('Solution of laplace equation using finite difference method')
figure(2)
plot(x,u,'-r')
grid on
xlabel('x-axis');
ylabel('u(x,y)');
title('Solution of laplace equation using finite difference method')