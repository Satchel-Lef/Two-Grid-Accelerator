function [Method_name,Method_name2] = Make_name(method,m,pre_smooth,post_smooth)
Method_name = [char(method),'(',num2str(m),')'];

name_temp = ['V_',num2str(pre_smooth,1),',',num2str(post_smooth,1), '-' ];

Method_name2 = [name_temp,Method_name];%The printed name
Method_name = ['V_{i,j}-',  Method_name]; %The general method name
end