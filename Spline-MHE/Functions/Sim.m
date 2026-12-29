function [x_sim,y_sim] = Sim(param,N,dt)

x0_star = param{1};
theta_star = param{2};

% RK4 Simulation
xik = theta_star;
xk = x0_star;
x_sim = [xk];
y_sim =[fy(x_sim)]; % y_sim = [];
for k=1:N
    [xk,yk] = Fsim(xk, xik,dt);
    x_sim = [x_sim xk];
    y_sim = [y_sim yk];
end


end