%% Convex Optimation single AUV tracking
%% 主函数
clc%清除命令行窗口
clear all%从工作区中删除项目、释放系统内存
close all%关闭一个或多个图窗
%% 仿真时间参数
global sampling_time
simulation_time=250;%仿真总时间
sampling_time=0.004; %采样时间0.01
sampling_frequency=ceil(simulation_time/sampling_time+1);%采样次数
plot_time=linspace(0,simulation_time,sampling_frequency); %画图所采用的时间参数
t = 0:sampling_time:simulation_time;%给出仿真时间向量
%% 仿真变量初始化
global k1 k2 k3 k4 k5 error
k1=10;k2=2;k3=1000;k4=0.01;k5=1;error=0;
j=0;K1=2;K2=0.5;K3=6;l=0.3;ll=0.05;%0.9，0.005%调大K2,调大k1和k2为100,1
v_k_3=1e6;f=0.024;z=0.5;d=1;vector=28;%f=0.05
Lff=[4,0,0,0,0,0;...
     -1,3,0,0,0,0;...
     0,-1,3,0,0,0;...
     -1,-1,-1,5,-1,0;...
     0,-1,0,0,4,-1;...
     0,0,0,-1,0,4];
B=[1,0,0,0,0,0;0,1,0,0,0,0;0,0,1,0,0,0;0,0,0,1,0,0;0,0,0,0,1,0;0,0,0,0,0,1];
Lfl=[-1,0,-1,-1,-1,0;...
     0,-1,-1,0,0,0;...
     -1,0,0,0,0,-1;...
     0,0,0,0,-1,0;...
     0,-1,0,-1,0,0;...
     -1,0,0,0,-1,-1];

states={[0 0 -25 0 0 0 0 0 0 0 0 0]';[0 -17 -8 0 0 0 0 0 0 0 0 0]';[8 -5 -19 0 0 0 0 0 0 0 0 0]';[-4,-12,-25,0,0,0,0,0,0,0,0,0]';[8 -5 -19 0 0 0 0 0 0 0 0 0]';[-4,-12,-25,0,0,0,0,0,0,0,0,0]'};
refer_states={[0 50 -8.5 0 0 0 0 0 0 0 0 0]';[0 40 -3.5 0 0 0 0 0 0 0 0 0]';[5 47 -6.8 0 0 0 0 0 0 0 0 0]';[-2.5,43,-9,0,0,0,0,0,0,0,0,0]';[3 29 -49 0 0 0 0 0 0 0 0 0]';[-2.5,43,-9,0,0,0,0,0,0,0,0,0]'};

new={zeros(6,1);zeros(6,1);zeros(6,1);zeros(6,1);zeros(6,1);zeros(6,1)};
x8_7_last=zeros(6,3);%新数据放末尾,位置，速度，时间点
x9_8_last=zeros(6,3);
x10_7_last=zeros(6,3);
x10_8_last=zeros(6,3);
x10_9_last=zeros(6,3);
x10_11_last=zeros(6,3);
x11_8_last=zeros(6,3);
x11_12_last=zeros(6,3);
x12_10_last=zeros(6,3);

x7_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};%新数据放末尾,位置，速度，触发函数数据，时间点
x8_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};
x9_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};
x10_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};
x11_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};
x12_last={zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4);zeros(6,4)};
tri_num_1=[1;1;1;1;1;1;1;1;1;1;1;1];%事件触发计数器
tri_time_1={zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency);...
            zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency);...
            zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency);zeros(1,sampling_frequency)};%事件触发触发时刻
x8_7=0;x9_8=0;x10_7=0;x10_8=0;x10_9=0;x10_11=0;x11_8=0;x11_12=0;x12_10=0;
SEITE78=1;SEITE710=1;SEITE89=1;SEITE810=1;SEITE811=1;SEITE910=1;SEITE1012=1;SEITE1110=1;SEITE1211=1;
lll=0.5;l2=0.1;l3=0.5;l4=1;l5=10;roumax=[1;1.5;2;1;1.5;2];rou=roumax;miu=[1;1;1;1;1;1];a1=5;
%% 参数条件
con1=Lff'*B+B*Lff;%大于0
con2=K1-K2*max(eig(Lff))-1-0.5*(K1*K2+K2^2*max(eig(Lff^2))+K2*max(svd(Lfl)));%大于0
con3=K2*min(eig(con1))-0.5*K2^2*max(eig(Lff^2))-1-max(svd(inv(Lff)*Lfl));
con4=2*K3-1-K1*K2*5;
%% 循环迭代
for i=0:sampling_time:simulation_time
    j=j+1;
    time=(j-1)*sampling_time%瞬时时刻
    time_quantum=[(j-1)*sampling_time,j*sampling_time];%龙格库塔积分时间段
    %% 控制律的表达形式
    %% AUV圆形轨迹
    x{1}=[vector*sin(f*time);vector*cos(f*time)+5;-50;0;0;-f*time];%atan2(-z,sqrt((0.5*cos(f*time))^2+(-0.5*sin(f*time))^2));
    x{2}=[vector*sin(f*time)-8;vector*cos(f*time)-8;-50;0;0;-f*time];
    x{3}=[vector*sin(f*time)+8;vector*cos(f*time)-8;-50;0;0;-f*time];
    x{4}=[vector*sin(f*time);vector*cos(f*time)+5;-60;0;0;-f*time];
    x{5}=[vector*sin(f*time)-8;vector*cos(f*time)-8;-60;0;0;-f*time];%atan2(-10*f*sin(f*time),10*f*cos(f*time))
    x{6}=[vector*sin(f*time)+8;vector*cos(f*time)-8;-60;0;0;-f*time];
    if i==0
        refer_states{1}(1:6)=(x{1}+x{3}+x{4}+x{5})/4+[2,4,4,0,0,0]';
        refer_states{2}(1:6)=(x{2}+x{3}+refer_states{1}(1:6))/3+[3,4,3,0,0,0]';
        refer_states{3}(1:6)=(x{1}+x{6}+refer_states{2}(1:6))/3+[3,2,3,0,0,0]';
        refer_states{4}(1:6)=(x{5}+refer_states{1}(1:6)+refer_states{2}(1:6)+refer_states{3}(1:6)+refer_states{5}(1:6))/5; % 5 7 8 9 11
        refer_states{6}(1:6)=(x{1}+x{5}+x{6}+refer_states{4}(1:6))/4+[3,2,3,0,0,0]';
        refer_states{5}(1:6)=(x{2}+x{4}+refer_states{2}(1:6)+refer_states{6}(1:6))/4+[3,2,3,0,0,0]'; % 2 5 8 12
        

        states{1}(1:6)=refer_states{1}(1:6)+[0.3,0.5,0.3,0,0,0]';
        states{2}(1:6)=refer_states{2}(1:6)+[0.3,0.2,0.1,0,0,0]';
        states{3}(1:6)=refer_states{3}(1:6)+[0.1,0.2,0.3,0,0,0]';
        states{4}(1:6)=refer_states{4}(1:6);
        states{5}(1:6)=refer_states{5}(1:6)+[0.2,0.3,0.2,0,0,0]';
        states{6}(1:6)=refer_states{6}(1:6)+[0.2,0.3,0.2,0,0,0]';
    end
    %% Event-triggered
    for ij=1:1:6
        if rou(ij)<=lll
            miu(ij)=0;
        else
            miu(ij)=1;
        end
    d_rou(ij) = miu(ij)*(-rou(ij)^2-a1*rou(ij));
    rou(ij) = rou(ij)+sampling_time*d_rou(ij);
    mintime(ij)=-1/a1*log((lll*roumax(ij)+lll*a1)/(lll*roumax(ij)+roumax(ij)*a1));
    end
    d_x8_7 = x8_7_last(:,2)+K3*(x8_7_last(:,2)*(time-x8_7_last(1,3))+x8_7_last(:,1)-x8_7);
    
    d_x9_8 = x9_8_last(:,2)+K3*(x9_8_last(:,2)*(time-x9_8_last(1,3))+x9_8_last(:,1)-x9_8);
    
    d_x10_7 = x10_7_last(:,2)+K3*(x10_7_last(:,2)*(time-x10_7_last(1,3))+x10_7_last(:,1)-x10_7);
    d_x10_8 = x10_8_last(:,2)+K3*(x10_8_last(:,2)*(time-x10_8_last(1,3))+x10_8_last(:,1)-x10_8);
    d_x10_9 = x10_9_last(:,2)+K3*(x10_9_last(:,2)*(time-x10_9_last(1,3))+x10_9_last(:,1)-x10_9);

    d_x10_11 = x10_11_last(:,2) + K3 * (x10_11_last(:,2) * (time - x10_11_last(1,3)) + x10_11_last(:,1) - x10_11);
    d_x11_8 = x11_8_last(:,2) + K3 * (x11_8_last(:,2) * (time - x11_8_last(1,3)) + x11_8_last(:,1) - x11_8);
    d_x11_12 = x11_12_last(:,2) + K3 * (x11_12_last(:,2) * (time - x11_12_last(1,3)) + x11_12_last(:,1) - x11_12);
    d_x12_10 = x12_10_last(:,2) + K3 * (x12_10_last(:,2) * (time - x12_10_last(1,3)) + x12_10_last(:,1) - x12_10);

    
    x8_7=x8_7+d_x8_7*sampling_time;
    
    x9_8=x9_8+d_x9_8*sampling_time;
    x10_7=x10_7+d_x10_7*sampling_time;
    x10_8=x10_8+d_x10_8*sampling_time;
    x10_9=x10_9+d_x10_9*sampling_time;

    x10_11=x10_11+d_x10_11*sampling_time;
    x11_8=x11_8+d_x11_8*sampling_time;
    x11_12=x11_12+d_x11_12*sampling_time;
    x12_10=x12_10+d_x12_10*sampling_time;


    trii11{1}=zeros(6,1);trii12{1}=zeros(6,1);trii13(1)=0;
    trii21{1}=zeros(6,1);trii22{1}=zeros(6,1);trii23(1)=0;
    trii31{1}=zeros(6,1);trii32{1}=zeros(6,1);trii33(1)=0;
    trii41{1}=zeros(6,1);trii42{1}=zeros(6,1);trii43(1)=0;
    trii51{1}=zeros(6,1);trii52{1}=zeros(6,1);trii53(1)=0;
    trii61{1}=zeros(6,1);trii62{1}=zeros(6,1);trii63(1)=0;
    for last=1:1:tri_num_1(7)
    trii1{last}=refer_states{1}(7:12)-trii11{last}+K3*(refer_states{1}(1:6)-trii12{last}-trii11{last}*(time-trii13(last)));
    end
    for last=1:1:tri_num_1(8)
    trii2{last}=refer_states{2}(7:12)-trii21{last}+K3*(refer_states{2}(1:6)-trii22{last}-trii21{last}*(time-trii23(last)));
    end
    for last=1:1:tri_num_1(9)
    trii3{last}=refer_states{3}(7:12)-trii31{last}+K3*(refer_states{3}(1:6)-trii32{last}-trii31{last}*(time-trii33(last)));
    end
    for last=1:1:tri_num_1(10)
    trii4{last}=refer_states{4}(7:12)-trii41{last}+K3*(refer_states{4}(1:6)-trii42{last}-trii41{last}*(time-trii43(last)));
    end
    for last=1:1:tri_num_1(11)
    trii5{last}=refer_states{5}(7:12)-trii51{last}+K3*(refer_states{5}(1:6)-trii52{last}-trii51{last}*(time-trii53(last)));
    end
    for last=1:1:tri_num_1(12)
    trii6{last}=refer_states{6}(7:12)-trii61{last}+K3*(refer_states{6}(1:6)-trii62{last}-trii61{last}*(time-trii63(last)));
    end    
    aaa=0;
    for i1=1:1:tri_num_1(7)
        aaa=aaa+l^(tri_num_1(7)-i1)*norm(trii1{i1})^2;
        tri(1)=6*aaa;
    end
    bbb=0;
    for i2=1:1:tri_num_1(8)
        bbb=bbb+l^(tri_num_1(8)-i2)*norm(trii2{i2})^2;
        tri(2)=6*bbb;
    end
    ccc=0;
    for i3=1:1:tri_num_1(9)
        ccc=ccc+l^(tri_num_1(9)-i3)*norm(trii3{i3})^2;
        tri(3)=6*ccc;
    end
    ddd=0;
    for i4=1:1:tri_num_1(10)
        ddd=ddd+l^(tri_num_1(10)-i4)*norm(trii4{i4})^2;
        tri(4)=6*ddd;
    end
    eee=0;
    for i5=1:1:tri_num_1(11)
        eee=eee+l^(tri_num_1(11)-i5)*norm(trii5{i5})^2;
        tri(5)=6*eee;
    end
    fff=0;
    for i6=1:1:tri_num_1(12)
        fff=fff+l^(tri_num_1(12)-i6)*norm(trii6{i6})^2;
        tri(6)=6*fff;
    end    
    %if tri(1)>=l2*exp(l3*(tri_time_1{7}(1,tri_num_1(7))-time)) && rou(1)<=lll
     if norm(refer_states{1}(1:6)-new{1})^2>=l4*exp(-l5*(time-tri_time_1{7}(1,tri_num_1(7)))) && rou(1)<=lll
        if rand<l
             SEITE78=0;
         else
             SEITE78=1;
         end 
        if SEITE78==1
            x8_7 = refer_states{1}(1:6);
            x8_7_last(:,1)=refer_states{1}(1:6);
            x8_7_last(:,2)=refer_states{1}(7:12);
            x8_7_last(1,3)=time;
        end
    
         if rand<l
             SEITE710=0;
         else
             SEITE710=1;
         end 
         if SEITE710==1
            x10_7 = refer_states{1}(1:6);
            x10_7_last(:,1)=refer_states{1}(1:6);
            x10_7_last(:,2)=refer_states{1}(7:12);
            x10_7_last(1,3)=time;
         end
         tri_num_1(7)=tri_num_1(7)+1;
         tri_time_1{7}(1,tri_num_1(7))=time;
         trii12{tri_num_1(7)}=refer_states{1}(1:6);
         trii11{tri_num_1(7)}=refer_states{1}(7:12);
         trii13(tri_num_1(7))=time;
         if rand>=l
            new{1}=refer_states{1}(1:6);
         end
         rou(1)=roumax(1);
    end
   % if tri(2)>=l2*exp(l3*(tri_time_1{8}(1,tri_num_1(8))-time)) && rou(2)<=lll
     if norm(refer_states{2}(1:6)-new{2})^2>=l4*exp(-l5*(time-tri_time_1{8}(1,tri_num_1(8)))) && rou(2)<=lll
         if rand<l
             SEITE89=0;
         else
             SEITE89=1;
         end
         if SEITE89==1
            x9_8 = refer_states{2}(1:6);
            x9_8_last(:,1)=refer_states{2}(1:6);
            x9_8_last(:,2)=refer_states{2}(7:12);
            x9_8_last(1,3)=time;
         end
    
         if rand<l
             SEITE810=0;
         else
             SEITE810=1;
         end 
         if SEITE810==1
            x10_8 = refer_states{2}(1:6);
            x10_8_last(:,1)=refer_states{2}(1:6);
            x10_8_last(:,2)=refer_states{2}(7:12);  
            x10_8_last(1,3)=time;
         end
         if rand<l
             SEITE811=0;
         else
             SEITE811=1;
         end 
         if SEITE811==1
            x11_8 = refer_states{2}(1:6);
            x11_8_last(:,1)=refer_states{2}(1:6);
            x11_8_last(:,2)=refer_states{2}(7:12);  
            x11_8_last(1,3)=time;
         end         
         tri_num_1(8)=tri_num_1(8)+1;
         tri_time_1{8}(1,tri_num_1(8))=time;
         trii22{tri_num_1(8)}=refer_states{2}(1:6);
         trii21{tri_num_1(8)}=refer_states{2}(7:12);
         trii23(tri_num_1(8))=time;
         if rand>=l
            new{2}=refer_states{2}(1:6);
         end
         rou(2)=roumax(2);
    end
    %if tri(3)>=l2*exp(l3*(tri_time_1{9}(1,tri_num_1(9))-time)) && rou(3)<=lll
     if norm(refer_states{3}(1:6)-new{3})^2>=l4*exp(-l5*(time-tri_time_1{9}(1,tri_num_1(9)))) && rou(3)<=lll
         if rand<l
             SEITE910=0;
         else
             SEITE910=1;
         end 
        if SEITE910==1
            x10_9 = refer_states{3}(1:6);
            x10_9_last(:,1)=refer_states{3}(1:6);
            x10_9_last(:,2)=refer_states{3}(7:12);
            x10_9_last(1,3)=time;
        end
        tri_num_1(9)=tri_num_1(9)+1;
        tri_time_1{9}(1,tri_num_1(9))=time;
        trii32{tri_num_1(9)}=refer_states{3}(1:6);
        trii31{tri_num_1(9)}=refer_states{3}(7:12);
        trii33(tri_num_1(9))=time;
        if rand>=l
           new{3}=refer_states{3}(1:6);
        end
        rou(3)=roumax(3);
    end
   % if tri(4)>=l2*exp(l3*(tri_time_1{10}(1,tri_num_1(10))-time)) && rou(4)<=lll
     if norm(refer_states{4}(1:6)-new{4})^2>=l4*exp(-l5*(time-tri_time_1{10}(1,tri_num_1(10)))) && rou(4)<=lll
         if rand<l
             SEITE1012=0;
         else
             SEITE1012=1;
         end 
        if SEITE1012==1
            x12_10 = refer_states{4}(1:6);
            x12_10_last(:,1)=refer_states{4}(1:6);
            x12_10_last(:,2)=refer_states{4}(7:12);
            x12_10_last(1,3)=time;
        end
        tri_num_1(10)=tri_num_1(10)+1;
        tri_time_1{10}(1,tri_num_1(10))=time;
        trii42{tri_num_1(10)}=refer_states{4}(1:6);
        trii41{tri_num_1(10)}=refer_states{4}(7:12);
        trii43(tri_num_1(10))=time;
        if rand>=l
           new{4}=refer_states{4}(1:6);
        end
        rou(4)=roumax(4);
    end
    %if tri(5)>=l2*exp(l3*(tri_time_1{11}(1,tri_num_1(11))-time)) && rou(5)<=lll
     if norm(refer_states{5}(1:6)-new{5})^2>=l4*exp(-l5*(time-tri_time_1{11}(1,tri_num_1(11)))) && rou(5)<=lll
         if rand<l
             SEITE1110=0;
         else
             SEITE1110=1;
         end 
        if SEITE1110==1
            x10_11 = refer_states{5}(1:6);
            x10_11_last(:,1)=refer_states{5}(1:6);
            x10_11_last(:,2)=refer_states{5}(7:12);
            x10_11_last(1,3)=time;
        end
        tri_num_1(11)=tri_num_1(11)+1;
        tri_time_1{11}(1,tri_num_1(11))=time;
        trii52{tri_num_1(11)}=refer_states{5}(1:6);
        trii51{tri_num_1(11)}=refer_states{5}(7:12);
        trii53(tri_num_1(11))=time;
        if rand>=l
           new{5}=refer_states{5}(1:6);
        end
        rou(5)=roumax(5);
    end
   % if tri(6)>=l2*exp(l3*(tri_time_1{12}(1,tri_num_1(12))-time)) && rou(6)<=lll
     if norm(refer_states{6}(1:6)-new{6})^2>=l4*exp(-l5*(time-tri_time_1{12}(1,tri_num_1(12)))) && rou(6)<=lll
         if rand<l
             SEITE1211=0;
         else
             SEITE1211=1;
         end 
        if SEITE1211==1
            x11_12 = refer_states{6}(1:6);
            x11_12_last(:,1)=refer_states{6}(1:6);
            x11_12_last(:,2)=refer_states{6}(7:12);
            x11_12_last(1,3)=time;
        end
        tri_num_1(12)=tri_num_1(12)+1;
        tri_time_1{12}(1,tri_num_1(12))=time;
        trii62{tri_num_1(12)}=refer_states{6}(1:6);
        trii61{tri_num_1(12)}=refer_states{6}(7:12);
        trii63(tri_num_1(12))=time;
        if rand>=l
           new{6}=refer_states{6}(1:6);
        end
        rou(6)=roumax(6);
    end
     refer_tao_7=-K1*(refer_states{1}(7:12)+K2*((refer_states{1}(1:6)-x{1}(1:6))+(refer_states{1}(1:6)-x{3}(1:6))+...
                  (refer_states{1}(1:6)-x{4}(1:6))+(refer_states{1}(1:6)-x{5}(1:6))));
     refer_tao_8=-K1*(refer_states{2}(7:12)+K2*((refer_states{2}(1:6)-x{2}(1:6))+(refer_states{2}(1:6)-x{3}(1:6))+...
                  (refer_states{2}(1:6)-x8_7)));
     refer_tao_9=-K1*(refer_states{3}(7:12)+K2*((refer_states{3}(1:6)-x{6}(1:6))+(refer_states{3}(1:6)-x{1}(1:6))+...
                  (refer_states{3}(1:6)-x9_8)));
     refer_tao_10=-K1*(refer_states{4}(7:12)+K2*((refer_states{4}(1:6)-x10_7)+(refer_states{4}(1:6)-x10_8)+...
                  (refer_states{4}(1:6)-x{5}(1:6))+(refer_states{4}(1:6)-x10_11)+(refer_states{4}(1:6)-x10_9)));%
     refer_tao_11=-K1*(refer_states{5}(7:12)+K2*((refer_states{5}(1:6)-x{2}(1:6))+(refer_states{5}(1:6)-x{4}(1:6))+...
                  (refer_states{5}(1:6)-x11_8)+(refer_states{5}(1:6)-x11_12)));
     refer_tao_12=-K1*(refer_states{6}(7:12)+K2*((refer_states{6}(1:6)-x{1}(1:6))+(refer_states{6}(1:6)-x{5}(1:6))+(refer_states{6}(1:6)-x{6}(1:6))+...
                  (refer_states{6}(1:6)-x12_10)));
    
    refer_states7 = ode4(@Reference_model,time_quantum,refer_states{1},refer_tao_7,time);
    refer_states{1} = refer_states7(end,:)';
    refer_states8 = ode4(@Reference_model,time_quantum,refer_states{2},refer_tao_8,time);
    refer_states{2} = refer_states8(end,:)';
    refer_states9 = ode4(@Reference_model,time_quantum,refer_states{3},refer_tao_9,time);
    refer_states{3} = refer_states9(end,:)';
    refer_states10 = ode4(@Reference_model,time_quantum,refer_states{4},refer_tao_10,time);
    refer_states{4} = refer_states10(end,:)';
    refer_states11 = ode4(@Reference_model,time_quantum,refer_states{5},refer_tao_11,time);
    refer_states{5} = refer_states11(end,:)';
    refer_states12 = ode4(@Reference_model,time_quantum,refer_states{6},refer_tao_12,time);
    refer_states{6} = refer_states12(end,:)';
    refer_tao={refer_tao_7;refer_tao_8;refer_tao_9;refer_tao_10;refer_tao_11;refer_tao_12};
    
    dW = mvnrnd(zeros(d,1),sampling_time*eye(d))'; % Noise%
    for k=1:1:6
        if time==0%
            H=eye(6);
        end
        [tao_n,d_R] = Nominal_controller(time,states{k},refer_states{k},refer_tao{k});
%         tao_s = Convex_controller(time,states{k},refer_states{k},H,v_k_3,refer_tao{k});
        tao_s = 0;
        tao = tao_n+tao_s;
            states_0 = ode4(@AUV_model,time_quantum,states{k},tao,time);
            states0 = states_0(end,:)';
            states{k} = states0+[zeros(6,1);ones(6,1)*0.2]*dW;
            
            taoo{k}=tao;
    end
        states_save{1}(j,:) = states{1};
        states_save{2}(j,:) = states{2};
        states_save{3}(j,:) = states{3};
        states_save{4}(j,:) = states{4};
        states_save{5}(j,:) = states{5};
        states_save{6}(j,:) = states{6};
        control_force{1}(j,:)=taoo{1};
        control_force{2}(j,:)=taoo{2};
        control_force{3}(j,:)=taoo{3};%
        control_force{4}(j,:)=taoo{4};%
        control_force{5}(j,:)=taoo{5};%
        control_force{6}(j,:)=taoo{6};%
      
    x_save{1}(j,:)=x{1};
    x_save{2}(j,:)=x{2};
    x_save{3}(j,:)=x{3};
    x_save{4}(j,:)=x{4};
    x_save{5}(j,:)=x{5};
    x_save{6}(j,:)=x{6};
    DW(j)=dW;
    refer_states_save{1}(j,:)=refer_states{1};
    refer_states_save{2}(j,:)=refer_states{2};
    refer_states_save{3}(j,:)=refer_states{3};
    refer_states_save{4}(j,:)=refer_states{4};
    refer_states_save{5}(j,:)=refer_states{5};
    refer_states_save{6}(j,:)=refer_states{6};
    %     tracking_error(j,1)=norm(states{1}(1:6)-refer_states{1}(1:6));%
    %     tracking_error(j,2)=norm(states{2}(1:6)-refer_states{2}(1:6));%
    %     tracking_error(j,3)=norm(states{3}(1:6)-refer_states{3}(1:6));%
    %     tracking_error(j,4)=norm(states{4}(1:6)-refer_states{4}(1:6));%
    etal=[x{1}(1:6);x{2}(1:6);x{3}(1:6);x{4}(1:6);x{5}(1:6);x{6}(1:6)];
    aa=kron(inv(Lff)*Lfl,eye(6));
    etad=kron(inv(Lff)*Lfl,eye(6))*etal;
    etae(1:6)=refer_states{1}(1:6)+etad(1:6);
    etae(7:12)=refer_states{2}(1:6)+etad(7:12);
    etae(13:18)=refer_states{3}(1:6)+etad(13:18);
    etae(19:24)=refer_states{4}(1:6)+etad(19:24);
    etae(25:30)=refer_states{5}(1:6)+etad(25:30);
    etae(31:36)=refer_states{6}(1:6)+etad(31:36);
    
    containment_error(j,1)=norm(etae(1:6));
    containment_error(j,2)=norm(etae(7:12));
    containment_error(j,3)=norm(etae(13:18));
    containment_error(j,4)=norm(etae(19:24));
    containment_error(j,5)=norm(etae(25:30));
    containment_error(j,6)=norm(etae(31:36));
    if j==1
    CJF(j,1)=containment_error(j,1)*sampling_time;%包含误差积分数据
    CJF(j,2)=containment_error(j,2)*sampling_time;
    CJF(j,3)=containment_error(j,3)*sampling_time;
    CJF(j,4)=containment_error(j,4)*sampling_time;
    CJF(j,5)=containment_error(j,5)*sampling_time;
    CJF(j,6)=containment_error(j,6)*sampling_time;
    
    % TJF(j,1)=tracking_error(j,1)*sampling_time;%追踪误差积分数据
    % TJF(j,2)=tracking_error(j,2)*sampling_time;
    % TJF(j,3)=tracking_error(j,3)*sampling_time;
    % TJF(j,4)=tracking_error(j,4)*sampling_time;
    else 
    CJF(j,1)=CJF(j-1,1)+containment_error(j,1)*sampling_time;
    CJF(j,2)=CJF(j-1,2)+containment_error(j,2)*sampling_time;
    CJF(j,3)=CJF(j-1,3)+containment_error(j,3)*sampling_time;
    CJF(j,4)=CJF(j-1,4)+containment_error(j,4)*sampling_time;
    CJF(j,5)=CJF(j-1,5)+containment_error(j,5)*sampling_time;
    CJF(j,6)=CJF(j-1,6)+containment_error(j,6)*sampling_time;
    
    % TJF(j,1)=TJF(j-1,1)+tracking_error(j,1)*sampling_time;
    % TJF(j,2)=TJF(j-1,2)+tracking_error(j,2)*sampling_time;
    % TJF(j,3)=TJF(j-1,3)+tracking_error(j,3)*sampling_time;
    % TJF(j,4)=TJF(j-1,4)+tracking_error(j,4)*sampling_time;
    end
    if j==1
         CJFC(j,1)=CJF(j,1);tt(j)=t(j);
         CJFC(j,2)=CJF(j,2);
         CJFC(j,3)=CJF(j,3);
         CJFC(j,4)=CJF(j,4);
         CJFC(j,5)=CJF(j,5);
         CJFC(j,6)=CJF(j,6);
    % 
    %      TJFC(j,1)=TJF(j,1);
    %      TJFC(j,2)=TJF(j,2);
    %      TJFC(j,3)=TJF(j,3);
    %      TJFC(j,4)=TJF(j,4);
    end
    if mod(j,2000)==0
        CJFC(j/2000+1,1)=CJF(j,1);tt(j/2000+1)=t(j);
        CJFC(j/2000+1,2)=CJF(j,2);
        CJFC(j/2000+1,3)=CJF(j,3);
        CJFC(j/2000+1,4)=CJF(j,4);
        CJFC(j/2000+1,5)=CJF(j,5);
        CJFC(j/2000+1,6)=CJF(j,6);
    % 
    %     TJFC(j/2000+1,1)=TJF(j,1);
    %     TJFC(j/2000+1,2)=TJF(j,2);
    %     TJFC(j/2000+1,3)=TJF(j,3);
    %     TJFC(j/2000+1,4)=TJF(j,4);
    end
    if j==25001
         CJFC(14,1)=CJF(j,1);tt(14)=t(j);
         CJFC(14,2)=CJF(j,2);
         CJFC(14,3)=CJF(j,3);
         CJFC(14,4)=CJF(j,4);
         CJFC(14,5)=CJF(j,5);
         CJFC(14,6)=CJF(j,6);
    
    %      TJFC(14,1)=TJF(j,1);
    %      TJFC(14,2)=TJF(j,2);
    %      TJFC(14,3)=TJF(j,3);
    %      TJFC(14,4)=TJF(j,4);
    end
     %% 事件间时间间隔
    for i1=2:tri_num_1(7)
        Inter_event_time_7(1,i1-1)=tri_time_1{7}(i1)-tri_time_1{7}(i1-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
    for i2=2:tri_num_1(8)
        Inter_event_time_8(1,i2-1)=tri_time_1{8}(i2)-tri_time_1{8}(i2-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
    for i3=2:tri_num_1(9)
        Inter_event_time_9(1,i3-1)=tri_time_1{9}(i3)-tri_time_1{9}(i3-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
    for i4=2:tri_num_1(10)
        Inter_event_time_10(1,i4-1)=tri_time_1{10}(i4)-tri_time_1{10}(i4-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
    for i5=2:tri_num_1(11)
        Inter_event_time_11(1,i5-1)=tri_time_1{11}(i5)-tri_time_1{11}(i5-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
    for i6=2:tri_num_1(12)
        Inter_event_time_12(1,i6-1)=tri_time_1{12}(i6)-tri_time_1{12}(i6-1);%事件间时间变量=此触发时刻-上一触发时刻
    end
end
width=1.5;width2=1;width3=0.8;radius=0.7;

figure(1)%航迹图

Pp(5)=plot3(refer_states_save{1}(:,1),refer_states_save{1}(:,2),refer_states_save{1}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 7','Color',[0 0.4470 0.7410]);hold on;
Pp(6)=plot3(refer_states_save{2}(:,1),refer_states_save{2}(:,2),refer_states_save{2}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 8','Color',[0.8500 0.3250 0.0980]);
Pp(7)=plot3(refer_states_save{3}(:,1),refer_states_save{3}(:,2),refer_states_save{3}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 9','Color',[0.4940 0.1840 0.5560]);
Pp(8)=plot3(refer_states_save{4}(:,1),refer_states_save{4}(:,2),refer_states_save{4}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 10','Color',[0.4660 0.6740 0.1880]);
Pp(9)=plot3(refer_states_save{5}(:,1),refer_states_save{5}(:,2),refer_states_save{5}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 11','Color',[0.3010 0.7450 0.9330]);
Pp(10)=plot3(refer_states_save{6}(:,1),refer_states_save{6}(:,2),refer_states_save{6}(:,3),'--','LineWidth',width,'DisplayName', 'Reference 12','Color',[0.9290 0.6940 0.1250]);
Pp(1)=plot3(states_save{1}(:,1),states_save{1}(:,2),states_save{1}(:,3),'LineWidth',width3,'DisplayName', 'AUV 7','Color',get(Pp(5),'Color'));
Pp(2)=plot3(states_save{2}(:,1),states_save{2}(:,2),states_save{2}(:,3),'LineWidth',width3,'DisplayName', 'AUV 8','Color',get(Pp(6),'Color'));
Pp(3)=plot3(states_save{3}(:,1),states_save{3}(:,2),states_save{3}(:,3),'LineWidth',width3,'DisplayName', 'AUV 9','Color',get(Pp(7),'Color'));
Pp(4)=plot3(states_save{4}(:,1),states_save{4}(:,2),states_save{4}(:,3),'LineWidth',width3,'DisplayName', 'AUV 10','Color',get(Pp(8),'Color'));
Pp(11)=plot3(states_save{5}(:,1),states_save{5}(:,2),states_save{5}(:,3),'LineWidth',width3,'DisplayName', 'AUV 11','Color',get(Pp(9),'Color'));
Pp(12)=plot3(states_save{6}(:,1),states_save{6}(:,2),states_save{6}(:,3),'LineWidth',width3,'DisplayName', 'AUV 12','Color',get(Pp(10),'Color'));
[xx,yy,zz]=sphere;
% for i=1:1:6
% surf(radius * xx + x_save{i}(1,1), radius * yy + x_save{i}(1,2), radius * zz + x_save{i}(1,3), 'FaceAlpha', 1,'FaceColor', get(PP(i),'Color'),'EdgeColor', 'none');
% 
% end
% for i=1:1:4
% surf(radius * xx + states_save{i}(1,1), radius * yy + states_save{i}(1,2), radius * zz + states_save{i}(1,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i),'Color'),'EdgeColor', 'none');
% end
 
for i=1:1:6
    surf(radius * xx + refer_states_save{i}(1,1), radius * yy + refer_states_save{i}(1,2), radius * zz + refer_states_save{i}(1,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i+4),'Color'),'EdgeColor', 'none');
end


% for i=1:1:6
% surf(radius * xx + x_save{i}((length(t)-mod(length(t),3))/3,1), radius * yy + x_save{i}((length(t)-mod(length(t),3))/3,2), radius * zz + x_save{i}((length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(PP(i),'Color'),'EdgeColor', 'none');
% 
% end
% for i=1:1:4
% surf(radius * xx + states_save{i}((length(t)-mod(length(t),3))/3,1), radius * yy + states_save{i}((length(t)-mod(length(t),3))/3,2), radius * zz + states_save{i}((length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i),'Color'),'EdgeColor', 'none');
% end

for i=1:1:6
    surf(radius * xx + refer_states_save{i}((length(t)-mod(length(t),3))/3,1), radius * yy + refer_states_save{i}((length(t)-mod(length(t),3))/3,2), radius * zz + refer_states_save{i}((length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i+4),'Color'),'EdgeColor', 'none');
end

% for i=1:1:6
% surf(radius * xx + x_save{i}(2*(length(t)-mod(length(t),3))/3,1), radius * yy + x_save{i}(2*(length(t)-mod(length(t),3))/3,2), radius * zz + x_save{i}(2*(length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(PP(i),'Color'),'EdgeColor', 'none');
% 
% end
% for i=1:1:4
% surf(radius * xx + states_save{i}(2*(length(t)-mod(length(t),3))/3,1), radius * yy + states_save{i}(2*(length(t)-mod(length(t),3))/3,2), radius * zz + states_save{i}(2*(length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i),'Color'),'EdgeColor', 'none');
% end

for i=1:1:6
    surf(radius * xx + refer_states_save{i}(2*(length(t)-mod(length(t),3))/3,1), radius * yy + refer_states_save{i}(2*(length(t)-mod(length(t),3))/3,2), radius * zz + refer_states_save{i}(2*(length(t)-mod(length(t),3))/3,3), 'FaceAlpha', 1,'FaceColor', get(Pp(i+4),'Color'),'EdgeColor', 'none');
end

P=plot3([x_save{3}(1,1) x_save{6}(1,1)],[x_save{3}(1,2) x_save{6}(1,2)],[x_save{3}(1,3) x_save{6}(1,3)],'LineWidth',width2,'Color',[0.6350 0.0780 0.1840]);
plot3([x_save{2}(1,1) x_save{5}(1,1)],[x_save{2}(1,2) x_save{5}(1,2)],[x_save{2}(1,3) x_save{5}(1,3)],'LineWidth',width2,'Color',get(P,'Color'));
plot3([x_save{1}(1,1) x_save{2}(1,1) x_save{3}(1,1) x_save{1}(1,1) x_save{4}(1,1) x_save{5}(1,1) x_save{6}(1,1) x_save{4}(1,1)],[x_save{1}(1,2) x_save{2}(1,2) x_save{3}(1,2) x_save{1}(1,2) x_save{4}(1,2) x_save{5}(1,2) x_save{6}(1,2) x_save{4}(1,2)],[x_save{1}(1,3) x_save{2}(1,3) x_save{3}(1,3) x_save{1}(1,3) x_save{4}(1,3) x_save{5}(1,3) x_save{6}(1,3) x_save{4}(1,3)],'LineWidth',width2,'Color',get(P,'Color'))

plot3([x_save{3}((length(t)-mod(length(t),3))/3,1) x_save{6}((length(t)-mod(length(t),3))/3,1)],[x_save{3}((length(t)-mod(length(t),3))/3,2) x_save{6}((length(t)-mod(length(t),3))/3,2)],[x_save{3}((length(t)-mod(length(t),3))/3,3) x_save{6}((length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'));
plot3([x_save{2}((length(t)-mod(length(t),3))/3,1) x_save{5}((length(t)-mod(length(t),3))/3,1)],[x_save{2}((length(t)-mod(length(t),3))/3,2) x_save{5}((length(t)-mod(length(t),3))/3,2)],[x_save{2}((length(t)-mod(length(t),3))/3,3) x_save{5}((length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'));
plot3([x_save{1}((length(t)-mod(length(t),3))/3,1) x_save{2}((length(t)-mod(length(t),3))/3,1) x_save{3}((length(t)-mod(length(t),3))/3,1) x_save{1}((length(t)-mod(length(t),3))/3,1) x_save{4}((length(t)-mod(length(t),3))/3,1) x_save{5}((length(t)-mod(length(t),3))/3,1) x_save{6}((length(t)-mod(length(t),3))/3,1) x_save{4}((length(t)-mod(length(t),3))/3,1)],[x_save{1}((length(t)-mod(length(t),3))/3,2) x_save{2}((length(t)-mod(length(t),3))/3,2) x_save{3}((length(t)-mod(length(t),3))/3,2) x_save{1}((length(t)-mod(length(t),3))/3,2) x_save{4}((length(t)-mod(length(t),3))/3,2) x_save{5}((length(t)-mod(length(t),3))/3,2) x_save{6}((length(t)-mod(length(t),3))/3,2) x_save{4}((length(t)-mod(length(t),3))/3,2)],[x_save{1}((length(t)-mod(length(t),3))/3,3) x_save{2}((length(t)-mod(length(t),3))/3,3) x_save{3}((length(t)-mod(length(t),3))/3,3) x_save{1}((length(t)-mod(length(t),3))/3,3) x_save{4}((length(t)-mod(length(t),3))/3,3) x_save{5}((length(t)-mod(length(t),3))/3,3) x_save{6}((length(t)-mod(length(t),3))/3,3) x_save{4}((length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'))


plot3([x_save{3}(2*(length(t)-mod(length(t),3))/3,1) x_save{6}(2*(length(t)-mod(length(t),3))/3,1)],[x_save{3}(2*(length(t)-mod(length(t),3))/3,2) x_save{6}(2*(length(t)-mod(length(t),3))/3,2)],[x_save{3}(2*(length(t)-mod(length(t),3))/3,3) x_save{6}(2*(length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'));
plot3([x_save{2}(2*(length(t)-mod(length(t),3))/3,1) x_save{5}(2*(length(t)-mod(length(t),3))/3,1)],[x_save{2}(2*(length(t)-mod(length(t),3))/3,2) x_save{5}(2*(length(t)-mod(length(t),3))/3,2)],[x_save{2}(2*(length(t)-mod(length(t),3))/3,3) x_save{5}(2*(length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'));
plot3([x_save{1}(2*(length(t)-mod(length(t),3))/3,1) x_save{2}(2*(length(t)-mod(length(t),3))/3,1) x_save{3}(2*(length(t)-mod(length(t),3))/3,1) x_save{1}(2*(length(t)-mod(length(t),3))/3,1) x_save{4}(2*(length(t)-mod(length(t),3))/3,1) x_save{5}(2*(length(t)-mod(length(t),3))/3,1) x_save{6}(2*(length(t)-mod(length(t),3))/3,1) x_save{4}(2*(length(t)-mod(length(t),3))/3,1)],[x_save{1}(2*(length(t)-mod(length(t),3))/3,2) x_save{2}(2*(length(t)-mod(length(t),3))/3,2) x_save{3}(2*(length(t)-mod(length(t),3))/3,2) x_save{1}(2*(length(t)-mod(length(t),3))/3,2) x_save{4}(2*(length(t)-mod(length(t),3))/3,2) x_save{5}(2*(length(t)-mod(length(t),3))/3,2) x_save{6}(2*(length(t)-mod(length(t),3))/3,2) x_save{4}(2*(length(t)-mod(length(t),3))/3,2)],[x_save{1}(2*(length(t)-mod(length(t),3))/3,3) x_save{2}(2*(length(t)-mod(length(t),3))/3,3) x_save{3}(2*(length(t)-mod(length(t),3))/3,3) x_save{1}(2*(length(t)-mod(length(t),3))/3,3) x_save{4}(2*(length(t)-mod(length(t),3))/3,3) x_save{5}(2*(length(t)-mod(length(t),3))/3,3) x_save{6}(2*(length(t)-mod(length(t),3))/3,3) x_save{4}(2*(length(t)-mod(length(t),3))/3,3)],'LineWidth',width2,'Color',get(P,'Color'))

%legend([PP(1),PP(2),PP(3),PP(4),PP(5),PP(6),Pp(1),Pp(2),Pp(3),Pp(4),Pp(5),Pp(6),Pp(7),Pp(8)],'Location','best');
%legend([PP(1),PP(2),PP(3),PP(4),PP(5),PP(6),Pp(5),Pp(6),Pp(7),Pp(8)],'Location','best');
legend([Pp(5),Pp(6),Pp(7),Pp(8),Pp(9),Pp(10),Pp(1),Pp(2),Pp(3),Pp(4),Pp(11),Pp(12)],'Location','best');
xlabel('x/m');
ylabel('y/m');
zlabel('z/m');
axis equal;
grid on;

% figure(2)%跟踪误差
% plot(t,tracking_error(:,1),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,tracking_error(:,2),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,tracking_error(:,3),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,tracking_error(:,4),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('i=7','i=8','i=9','i=10','Location','best');
% xlabel('t/s');
% ylabel('The norm of tracking error ||{\eta}_{xi}||');
% 
% figure(3)%控制力
% subplot(3,1,1)
% plot(t,control_force{1}(:,1),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,1),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,1),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,1),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{ui}(N)');
% subplot(3,1,2)
% plot(t,control_force{1}(:,2),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,2),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,2),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,2),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{vi}(N)');
% subplot(3,1,3)
% plot(t,control_force{1}(:,3),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,3),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,3),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,3),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{wi}(N)');
% figure(33)%控制力矩
% subplot(3,1,1)
% plot(t,control_force{1}(:,4),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,4),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,4),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,4),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{pi}(N·m)');
% subplot(3,1,2)
% plot(t,control_force{1}(:,5),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,5),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,5),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,5),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{qi}(N·m)');%ALT+0183中间点
% subplot(3,1,3)
% plot(t,control_force{1}(:,6),'LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(t,control_force{2}(:,6),'LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(t,control_force{3}(:,6),'LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(t,control_force{4}(:,6),'LineWidth',width,'Color',get(Pp(4),'Color'));
% legend('AUV7','AUV8','AUV9','AUV10','Location','best');
% xlabel('t/s');
% ylabel('{\tau}_{ri}(N·m)');

%% 最小时间
vv=4;
figure(4)
scatter(tri_time_1{7}(3:size(Inter_event_time_7,2)+1),Inter_event_time_7(1,2:size(Inter_event_time_7,2)),vv,'r','fill');
hold on
bar(tri_time_1{7}(3:size(Inter_event_time_7,2)+1),Inter_event_time_7(1,2:size(Inter_event_time_7,2)),1.5,'c');
title('Inter-event time for AUV7');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');

figure(5)
scatter(tri_time_1{8}(3:size(Inter_event_time_8,2)+1),Inter_event_time_8(1,2:size(Inter_event_time_8,2)),vv,'r','fill');
hold on
bar(tri_time_1{8}(3:size(Inter_event_time_8,2)+1),Inter_event_time_8(1,2:size(Inter_event_time_8,2)),1.5,'c');
title('Inter-event time for AUV8');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');

figure(6)
scatter(tri_time_1{9}(3:size(Inter_event_time_9,2)+1),Inter_event_time_9(1,2:size(Inter_event_time_9,2)),vv,'r','fill');
hold on
bar(tri_time_1{9}(3:size(Inter_event_time_9,2)+1),Inter_event_time_9(1,2:size(Inter_event_time_9,2)),1.5,'c');
title('Inter-event time for AUV9');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');

figure(44)
scatter(tri_time_1{10}(3:size(Inter_event_time_10,2)+1),Inter_event_time_10(1,2:size(Inter_event_time_10,2)),vv,'r','fill');
hold on
bar(tri_time_1{10}(3:size(Inter_event_time_10,2)+1),Inter_event_time_10(1,2:size(Inter_event_time_10,2)),1.5,'c');
title('Inter-event time for AUV10');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');

figure(55)
scatter(tri_time_1{11}(3:size(Inter_event_time_11,2)+1),Inter_event_time_11(1,2:size(Inter_event_time_11,2)),vv,'r','fill');
hold on
bar(tri_time_1{11}(3:size(Inter_event_time_11,2)+1),Inter_event_time_11(1,2:size(Inter_event_time_11,2)),1.5,'c');
title('Inter-event time for AUV11');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');

figure(66)
scatter(tri_time_1{12}(3:size(Inter_event_time_12,2)+1),Inter_event_time_12(1,2:size(Inter_event_time_12,2)),vv,'r','fill');
hold on
bar(tri_time_1{12}(3:size(Inter_event_time_12,2)+1),Inter_event_time_12(1,2:size(Inter_event_time_12,2)),1.5,'c');
title('Inter-event time for AUV12');
xlabel('Triggering time/s')
ylabel('Inter-event time/s');
%% 参考系统包含误差
figure(7)
plot(t,containment_error(:,1),'--','LineWidth',width,'Color',get(Pp(5),'Color'));hold on;
plot(t,containment_error(:,2),'--','LineWidth',width,'Color',get(Pp(6),'Color'));
plot(t,containment_error(:,3),'--','LineWidth',width,'Color',get(Pp(7),'Color'));
plot(t,containment_error(:,4),'--','LineWidth',width,'Color',get(Pp(8),'Color'));
plot(t,containment_error(:,5),'--','LineWidth',width,'Color',get(Pp(9),'Color'));
plot(t,containment_error(:,6),'--','LineWidth',width,'Color',get(Pp(10),'Color'));
plot(mydata.t,mydata.containment_error(:,1),'LineWidth',width,'Color',get(Pp(5),'Color'));hold on;
plot(mydata.t,mydata.containment_error(:,2),'LineWidth',width,'Color',get(Pp(6),'Color'));
plot(mydata.t,mydata.containment_error(:,3),'LineWidth',width,'Color',get(Pp(7),'Color'));
plot(mydata.t,mydata.containment_error(:,4),'LineWidth',width,'Color',get(Pp(8),'Color'));
plot(mydata.t,mydata.containment_error(:,5),'LineWidth',width,'Color',get(Pp(9),'Color'));
plot(mydata.t,mydata.containment_error(:,6),'LineWidth',width,'Color',get(Pp(10),'Color'));
legend('i=7','i=8','i=9','i=10','i=11','i=12','i=7','i=8','i=9','i=10','i=11','i=12','Location','best');
xlabel('t/s');
ylabel('The norm of containment error ||{x}_{ei}||');
%% 包含误差积分
figure(8)
plot(tt,CJFC(:,1),'--o','LineWidth',width,'Color',get(Pp(5),'Color'));hold on;
plot(tt,CJFC(:,2),'--s','LineWidth',width,'Color',get(Pp(6),'Color'));
plot(tt,CJFC(:,3),'--^','LineWidth',width,'Color',get(Pp(7),'Color'));
plot(tt,CJFC(:,4),'--p','LineWidth',width,'Color',get(Pp(8),'Color'));
plot(tt,CJFC(:,5),'--+','LineWidth',width,'Color',get(Pp(9),'Color'));
plot(tt,CJFC(:,6),'--*','LineWidth',width,'Color',get(Pp(10),'Color'));
plot(mydata.tt,mydata.CJFC(:,1),'-o','LineWidth',width,'Color',get(Pp(5),'Color'));hold on;
plot(mydata.tt,mydata.CJFC(:,2),'-s','LineWidth',width,'Color',get(Pp(6),'Color'));
plot(mydata.tt,mydata.CJFC(:,3),'-^','LineWidth',width,'Color',get(Pp(7),'Color'));
plot(mydata.tt,mydata.CJFC(:,4),'-p','LineWidth',width,'Color',get(Pp(8),'Color'));
plot(mydata.tt,mydata.CJFC(:,5),'-+','LineWidth',width,'Color',get(Pp(9),'Color'));
plot(mydata.tt,mydata.CJFC(:,6),'-*','LineWidth',width,'Color',get(Pp(10),'Color'));
legend('i=7','i=8','i=9','i=10','i=11','i=12','i=7','i=8','i=9','i=10','i=11','i=12','Location','best');
xlabel('t/s');
ylabel('$\int_{0}^{t}\left\| {{\mathbf{x}}_{ei}} \right\|dt$','Interpreter','latex');
%% 跟踪误差积分
% figure(9)
% plot(tt,TJFC(:,1),'-o','LineWidth',width,'Color',get(Pp(1),'Color'));hold on;
% plot(tt,TJFC(:,2),'-s','LineWidth',width,'Color',get(Pp(2),'Color'));
% plot(tt,TJFC(:,3),'-^','LineWidth',width,'Color',get(Pp(3),'Color'));
% plot(tt,TJFC(:,4),'-p','LineWidth',width,'Color',get(Pp(4),'Color'));
% xlabel('t/s');
% ylabel('$\int_{0}^{t}\left\| {{\mathbf{\eta}}_{xi}} \right\|dt$','Interpreter','latex');
fprintf('finish');
figure(10)
plot(t,DW,'LineWidth',width);
%% AUV dynamics 
function d_states = AUV_model(time_quantum,states,tao,t)
velocity = states(7:12);
[M,C,D,g] = AUV_paramters(states);
R=Transformation(states);
d_eta=R*velocity;
d_velocity=inv(M)*(tao-g-D*velocity-C*velocity);
d_states = [d_eta;d_velocity];
end
%% AUV paramters
function [M,C,D,g] = AUV_paramters(states)
eta = states(1:6);
x=states(1);y=states(2);z=states(3);phi=states(4);seite=states(5);pesai=states(6);
velocity = states(7:12);
u=velocity(1);v=velocity(2);w=velocity(3);p=velocity(4);q=velocity(5);r=velocity(6);
v1=[u,v,w]';v2=[p,q,r]';
S_v1=Cross(v1);S_v2=Cross(v2);
m=225;
r_G=[0,0,0]';
r_B=[0,0,0.05]';
x_G=r_G(1);y_G=r_G(2);z_G=r_G(3);x_B=r_B(1);y_B=r_B(2);z_B=r_B(3);
S_r_G=Cross(r_G);
S_v2_rG=S_v2*r_G;
S_S_v2_rG=Cross(S_v2_rG);
I0=[8,0,0;0,20,0;0,0,20];
M_RB=[m*eye(3),-m*S_r_G;m*S_r_G,I0];
M_A=diag([67,140,140,0,2.5,2.5]);
M=M_RB+M_A;
W=2196;B=2219;
g=[(W-B)*sin(seite);-(W-B)*cos(seite)*sin(phi);-(W-B)*cos(seite)*cos(phi);-(y_G*W-y_B*B)*cos(seite)*cos(phi)+(z_G*W-z_B*B)*cos(seite)*sin(phi);(z_G*W-z_B*B)*sin(seite)+(x_G*W-x_B*B)*cos(seite)*cos(phi);-(x_G*W-x_B*B)*cos(seite)*sin(phi)-(y_G*W-y_B*B)*sin(seite)];
I0_v2=I0*v2;
S_I0_v2=Cross(I0_v2);
D=diag([50*abs(u),100*abs(v),100*abs(w),5+10*abs(p),20+80*abs(q),20+80*abs(r)]);
C_RB=[zeros(3),-m*S_v1-m*S_S_v2_rG;-m*S_v1-m*S_S_v2_rG,m*S_S_v2_rG-S_I0_v2];
C_A=[0,0,0,0,140*w,-140*v;0,0,0,-140*w,0,67*u;0,0,0,140*v,-67*u,0;0,140*w,-140*v,0,2.5*r,-2.5*q;-140*w,0,67*u,-2.5*r,0,0;140*v,-67*u,0,2.5*q,0,0];
C=C_RB+C_A;
end
%% Transformation matrix
function R=Transformation(states)
s1=sin(states(4));
s2=sin(states(5));
s3=sin(states(6));
c1=cos(states(4));
c2=cos(states(5));
c3=cos(states(6));
t1=tan(states(4));
t2=tan(states(5));
t3=tan(states(6));
R1=[c3*c2,-s3*c1+c3*s2*s1,s3*s1+c3*c1*s2;s3*c2,c3*c1+s3*s2*s1,-c3*s1+s3*c1*s2;-s2,c2*s1,c2*c1];
R2=[1,s1*t2,c1*t2;0,c1,-s1;0,s1/c2,c1/c2];
R=[R1,zeros(3);zeros(3),R2];
end
%% Nominal tracking controller
function [tao_n,d_R] = Nominal_controller(t,states,states_d,refer_tao)
global k1 k2
eta = states(1:6);
x=states(1);y=states(2);z=states(3);phi=states(4);seite=states(5);pesai=states(6);
velocity = states(7:12);
u=velocity(1);v=velocity(2);w=velocity(3);p=velocity(4);q=velocity(5);r=velocity(6);
eta_d = states_d(1:6);
%eta_d(6)=normalize_angle(eta_d(6));
d_eta_d = states_d(7:12);
dd_eta_d = refer_tao;
R = Transformation(states);
[M,C,D,g] = AUV_paramters(states);
d_eta = R*velocity;
d_eta_r = d_eta_d-k2*(eta-eta_d);
dd_eta_r = dd_eta_d-k2*(d_eta-d_eta_d);
d_R=[-sin(pesai)*r*cos(seite)-cos(pesai)*sin(seite)*q,-cos(pesai)*r*cos(phi)+sin(pesai)*sin(phi)*p-sin(pesai)*r*sin(seite)*sin(phi)+cos(pesai)*cos(seite)*q*sin(phi)+cos(pesai)*sin(seite)*cos(phi)*p,cos(pesai)*r*sin(phi)+sin(pesai)*cos(phi)*p-sin(pesai)*r*cos(phi)*sin(seite)-cos(pesai)*sin(phi)*p*sin(seite)+cos(pesai)*cos(phi)*cos(seite)*q,0,0,0;...
    cos(pesai)*r*cos(seite)-sin(pesai)*sin(seite)*q,-sin(pesai)*r*cos(phi)-cos(pesai)*sin(phi)*p+cos(pesai)*r*sin(seite)*sin(phi)+sin(pesai)*cos(seite)*q*sin(phi)+sin(pesai)*sin(seite)*cos(phi)*p,sin(pesai)*r*sin(phi)-cos(pesai)*cos(phi)*p+cos(pesai)*r*cos(phi)*sin(seite)-sin(pesai)*sin(phi)*p*sin(seite)+sin(pesai)*cos(phi)*cos(seite)*q,0,0,0;...
    -cos(seite)*q,-sin(seite)*q*sin(phi)+cos(seite)*cos(phi)*p,-sin(seite)*q*cos(phi)-cos(seite)*sin(phi)*p,0,0,0;...
    0,0,0,0,cos(phi)*p*tan(seite)+sin(phi)*sec(seite)^2*q,-sin(phi)*p*tan(seite)+cos(phi)*sec(seite)^2*q;0,0,0,0,-sin(phi)*p,-cos(phi)*p;0,0,0,0,(cos(phi)*p*cos(seite)+sin(seite)*q*sin(phi))/cos(seite)/cos(seite),(-sin(phi)*p*cos(seite)+sin(seite)*q*cos(phi))/cos(seite)/cos(seite)];
tao_n = M*inv(R)*dd_eta_r+(-M*inv(R)*d_R*inv(R)+C*inv(R)+D*inv(R))*d_eta_r+g-k1*(d_eta-d_eta_r);
end
%% Convex initialization
function H = Convex_initial(t,states,states_d,refer_tao)
global k1 k4 k5
R = Transformation(states);
[tao_n,d_R] = Nominal_controller(t,states,states_d,refer_tao);
[M,C,D,g] = AUV_paramters(states);
A = R*inv(R)*d_R*inv(R)-R*inv(M)*C*inv(R)-R*inv(M)*D*inv(R)-R*inv(M)*k1;
cvx_begin sdp quiet
    variable v_H_1(6,6) semidefinite
    variable kai
    variable v_k_3 nonnegative
    variable alph nonnegative
    variable beite nonnegative
    minimize (kai)
    subject to
        eye(6) <= v_H_1 <= beite*eye(6);
        A*v_H_1+v_H_1*A'-alph*R*inv(M)*(R*inv(M))'+v_k_3*eye(6) <= 0;
        [v_k_3*eye(6)+alph*R*inv(M)*inv(M)'*R'-k5*v_H_1 v_H_1;v_H_1 inv_pos(k4)*eye(6)*alph] >= 0;
        kai-beite >= 0;
cvx_end
H_1 = v_H_1/alph;%V_H_1是W~=vM^-1
H = inv(H_1);%H就是度量M
end
%% Check feasibility of Convex constraints
function [f1,f2] = check_feasibility(t,states,H,states_d,refer_tao)
global k1 k2 k3 k4 k5
eta = states(1:6);
velocity = states(7:12);
eta_d = states_d(1:6);
d_eta_d = states_d(7:12);
dd_eta_d = refer_tao;
R = Transformation(states);
d_eta = R*velocity;
d_eta_r = d_eta_d-k2*(eta-eta_d);
s=d_eta-d_eta_r;
R = Transformation(states);
[tao_n,d_R] = Nominal_controller(t,states,states_d,refer_tao);
[M,C,D,g] = AUV_paramters(states);
A = R*inv(R)*d_R*inv(R)-R*inv(M)*C*inv(R)-R*inv(M)*D*inv(R)-R*inv(M)*k1;
f1 = s'*(H*A+A'*H-H*R*inv(M)*(R*inv(M))'*H+k3*H^2)*s;
f2 = -s'*(k3*H^2+H*R*inv(M)*(R*inv(M))'*H-k4*eye(6)-k5*H)*s;
end
%% Relaxed Convex algorithm
function H_next = Relaxed_Convex(t,states,H,v_k_3,states_d,refer_tao)
        global sampling_time error k1 k4 k5
        max_H_y=1;
        error_prev = error;
    error = max(eig(H))/min(eig(H))+max_H_y*max(eig(H))/min(eig(H))/min(eig(H));
    [f1,f2] = check_feasibility(t,states,H,states_d,refer_tao);
 if (error-error_prev >= 0) || (f1 >= 0) || (f2 >= 0)
%         alph=2;
        R = Transformation(states);
[tao_n,d_R] = Nominal_controller(t,states,states_d,refer_tao);
[M,C,D,g] = AUV_paramters(states);
A = R*inv(R)*d_R*inv(R)-R*inv(M)*C*inv(R)-R*inv(M)*D*inv(R)-R*inv(M)*k1;
%         v_H_1_prev=alph*inv(H);
% v_H_1_prev=v_H_1;
    cvx_begin sdp quiet
        variable v_H_1(6,6) semidefinite
        variables kai
        variable v_k_3 nonnegative
        variable alph nonnegative
        variable beite nonnegative
        minimize (kai)
        subject to
            eye(6) <= v_H_1 <= beite*eye(6);
            d_v_H_1 = (v_H_1-alph*inv(H))/sampling_time;
            -d_v_H_1+A*v_H_1+v_H_1*A'-alph*R*inv(M)*(R*inv(M))'+v_k_3*eye(6) <= 0;
            [v_k_3*eye(6)+alph*R*inv(M)*inv(M)'*R'-k5*v_H_1 v_H_1;v_H_1 inv_pos(k4)*eye(6)*alph] >= 0;
            kai-beite-quad_over_lin(beite,alph)*max_H_y >= 0;
    cvx_end
    v_H_1_next = v_H_1;
    H_next= inv(v_H_1_next/alph);
else
       H_next = H; 
end
end
%% Convex tracking controller
function tao_s = Convex_controller(t,states,states_d,H,v_k_3,refer_tao)
global k2
eta = states(1:6);
velocity = states(7:12);
eta_d = states_d(1:6);
d_eta_d = states_d(7:12);
dd_eta_d = refer_tao;
R = Transformation(states);
d_eta = R*velocity;
d_eta_r = d_eta_d-k2*(eta-eta_d);
s=d_eta-d_eta_r;
[M,C,D,g] = AUV_paramters(states);
H_next = Relaxed_Convex(t,states,H,v_k_3,states_d,refer_tao);
tao_s=-inv(M')*R'*H_next*s;
end
%% Cross product
function S=Cross(x)
S=[0,-x(3),x(2);x(3),0,-x(1);-x(2),x(1),0];
end
%% 4 order Runge-Kutta
function Y = ode4(odefun,tspan,y0,varargin)
if ~isnumeric(tspan)
  error('TSPAN should be a vector of integration steps.');
end

if ~isnumeric(y0)
  error('Y0 should be a vector of initial conditions.');
end

h = diff(tspan);
if any(sign(h(1))*h <= 0)
  error('Entries of TSPAN are not in order.') 
end  

try
  f0 = feval(odefun,tspan(1),y0,varargin{:});
catch
  msg = ['Unable to evaluate the ODEFUN at t0,y0. ',lasterr];
  error(msg);  
end  

y0 = y0(:);   % Make a column vector.
if ~isequal(size(y0),size(f0))
  error('Inconsistent sizes of Y0 and f(t0,y0).');
end  

neq = length(y0);
N = length(tspan);
Y = zeros(neq,N);
F = zeros(neq,4);

Y(:,1) = y0;
for i = 2:N
  ti = tspan(i-1);
  hi = h(i-1);
  yi = Y(:,i-1);
  F(:,1) = feval(odefun,ti,yi,varargin{:});
  F(:,2) = feval(odefun,ti+0.5*hi,yi+0.5*hi*F(:,1),varargin{:});
  F(:,3) = feval(odefun,ti+0.5*hi,yi+0.5*hi*F(:,2),varargin{:});  
  F(:,4) = feval(odefun,tspan(i),yi+hi*F(:,3),varargin{:});
  Y(:,i) = yi + (hi/6)*(F(:,1) + 2*F(:,2) + 2*F(:,3) + F(:,4));
end
Y = Y.';
end
%% Reference system dynamics 
function d_refer_states = Reference_model(time_quantum,refer_states,refer_tao,t)
d_x_1=refer_states(7:12);
d_refer_velocity=refer_tao;
d_refer_states = [d_x_1;d_refer_velocity];
end
%% 角度正则化
function angle = normalize_angle(ini_angle)
    angle = mod(ini_angle + pi, 2*pi) - pi;
end