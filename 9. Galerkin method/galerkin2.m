% Use Galerkin weighted residual method to approximate the solution of the
% boundary value problem
%
% d^2y/dx^2 + y = -1,   0 < x < 1,
% y(0) = 0,  y(1) = 0
%
% and compare with the exact solution
% y(x) = -1 + cos(x) + ((1 - cos(1))/sin(1))*sin(x)

function galerkin2
clc
clf
clear all
a = 0;
b = 1;
n = 6;
m = 20;
x = linspace(a, b, m);
y = zeros(size(x));
A = zeros(n, n);
D = zeros(n, 1);
for i = 1:n
    D(i) = -1/(i+1) + 1/(i+2);
    for j = 1:n
        A(i,j) = j*(j-1)/(i+j-1) - (2*j^2)/(i+j) + (j^2+j+1)/(i+j+1) ...
                 - 2/(i+j+2) + 1/(i+j+3);
    end
end
c = A^(-1)*D;
for j = 1:n
    y = y + c(j)*x.^j.*(1-x);
end
ey = -1 + cos(x) + ((1 - cos(1))/sin(1))*sin(x);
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