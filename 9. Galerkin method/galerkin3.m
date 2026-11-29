% Use Galerkin weighted residual method to approximate the solution of the
% boundary value problem
%
% d^2y/dx^2 + y + 2*x*(1 - x) = 0,   0 < x < 1,
% y(0) = 0,  y(1) = 1/2
%
% and compare with the exact solution
% y(x) = 4*cos(x) - 2*x + 2*x^2 - ((8*cos(1) - 9)/(2*sin(1)))*sin(x) - 4

function galerkin3
clc
clf
clear all
a = 0;
b = 1;
n = 6;
m = 20;
x = linspace(a, b, m);
y = x/2;
A = zeros(n, n);
D = zeros(n, 1);
for i = 1:n
    D(i) = -5/(2*(i+2)) + 9/(2*(i+3)) - 2/(i+4);
    for j = 1:n
        A(i,j) = j*(j-1)/(i+j-1) - (2*j^2)/(i+j) + (j^2+j+1)/(i+j+1) ...
                 - 2/(i+j+2) + 1/(i+j+3);
    end
end
c = A^(-1)*D;
for j = 1:n
    y = y + c(j)*x.^j.*(1-x);
end
ey = 4*cos(x) - 2*x + 2*x.^2 - ((8*cos(1) - 9)/(2*sin(1)))*sin(x) - 4;
plot(x, y, '-b')
hold on
plot(x, ey, '*k')
grid on
hold off
legend('Galerkin approximation', 'exact solution')
xlabel('x axis');
ylabel('y axis');
fprintf('     x        approximate    exact      Abserror\n');
for i = 1:m
    fprintf('%11.5f %11.5f %11.5f %11.5f\n', x(i), y(i), ey(i), abs(ey(i)-y(i)));
end