
clc;
clear;
close all;

%% Experimental data
f = [20 40 60 80 100];  % Excitation frequency (Hz)

% Magnet Direction (1) - Voltage
V_full_1 = [3.0 2.5 2.5 2.5 2.5];
V_opt_1  = [25 23 20 17.5 16];

% Magnet Direction (2) - Voltage
V_full_2 = [9 6.5 6.2 6.5 8];
V_opt_2  = [30 30.5 29.5 28.5 32];

% Magnet Direction (1) - Power
P_full_1 = [0.0018 0.0017 0.0021 0.0022 0.0025];
P_opt_1  = [0.0128 0.0140 0.0138 0.0150 0.0144];

% Magnet Direction (2) - Power
P_full_2 = [0.045 0.070 0.090 0.140 0.270];
P_opt_2  = [0.13 0.23 0.29 0.39 0.59];

%% Plot formatting
blue = [0 0 1];
green = [0.1 0.55 0.1];

figure('Color','w','Position',[100 100 1100 600]);

%% (a) Magnet Direction (1) - Voltage
subplot(2,2,1);

plot(f,V_full_1,'o','Color',blue,...
    'MarkerSize',5,'LineWidth',1.2);
hold on;

plot(f,V_opt_1,'x','Color',green,...
    'MarkerSize',6,'LineWidth',1.5);

title('Magnet Direction (1)');
xlabel('Excitation Frequency (Hz)');
ylabel('Voltage PP (mV)');

xlim([0 120]);
ylim([0 30]);
xticks(0:20:120);
grid on;
box on;
text(-0.15,1.05,'a)','Units','normalized',...
    'FontWeight','bold','FontSize',11);

%% (b) Magnet Direction (2) - Voltage
subplot(2,2,2);

plot(f,V_full_2,'o','Color',blue,...
    'MarkerSize',5,'LineWidth',1.2);
hold on;

plot(f,V_opt_2,'x','Color',green,...
    'MarkerSize',6,'LineWidth',1.5);

title('Magnet Direction (2)');
xlabel('Excitation Frequency (Hz)');
ylabel('Voltage PP (mV)');

xlim([0 120]);
ylim([0 40]);
xticks(0:20:120);
grid on;
box on;
text(-0.15,1.05,'b)','Units','normalized',...
    'FontWeight','bold','FontSize',11);

%% (c) Magnet Direction (1) - Power
subplot(2,2,3);

plot(f,P_full_1,'o','Color',blue,...
    'MarkerSize',5,'LineWidth',1.2);
hold on;

plot(f,P_opt_1,'x','Color',green,...
    'MarkerSize',6,'LineWidth',1.5);

xlabel('Excitation Frequency (Hz)');
ylabel('Power (mW)');

xlim([0 120]);
ylim([0 0.015]);
xticks(0:20:120);
yticks(0:0.005:0.015);
grid on;
box on;
text(-0.15,1.05,'c)','Units','normalized',...
    'FontWeight','bold','FontSize',11);

%% (d) Magnet Direction (2) - Power
subplot(2,2,4);

plot(f,P_full_2,'o','Color',blue,...
    'MarkerSize',5,'LineWidth',1.2);
hold on;

plot(f,P_opt_2,'x','Color',green,...
    'MarkerSize',6,'LineWidth',1.5);

xlabel('Excitation Frequency (Hz)');
ylabel('Power (mW)');

xlim([0 120]);
ylim([0 0.6]);
xticks(0:20:120);
yticks(0:0.1:0.6);
grid on;
box on;
text(-0.15,1.05,'d)','Units','normalized',...
    'FontWeight','bold','FontSize',11);

%% Common legend
legend({'Full Plate','Optimized Design'},...
    'Location','southoutside',...
    'Orientation','horizontal');

%% Global formatting
set(findall(gcf,'Type','axes'),...
    'FontName','Arial',...
    'FontSize',10,...
    'LineWidth',0.8);

set(findall(gcf,'Type','text'),...
    'FontName','Arial');

