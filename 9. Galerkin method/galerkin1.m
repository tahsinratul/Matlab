% Use Galerkin weighted residual method to approximate the solution of the
% initial value problem
%
% dy/dx + y = 1,   0 < x < 1,
% y(0) = 0
%
% and compare with the exact solution
% y(x) = 1 - exp(-x)

function galerkin1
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
    D(i) = 1/(i+1);
    for j = 1:n
        A(i,j) = j/(i+j) + 1/(i+j+1);
    end
end
c = A^(-1)*D;
for j = 1:n
    y = y + c(j)*x.^j;
end
ey = 1 - exp(-x);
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
