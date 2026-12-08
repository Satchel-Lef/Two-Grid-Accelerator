function table = make_table_its_time(Tab_its,Tab_time,Tab_res,m, prePost_mod,f_type)
[r,c] = size(Tab_its);


 for row = 1:r
     if mod(row,r)==1
         pre = prePost_mod*1;
         post = 0;

     elseif mod(row,r)==2
         pre = 0;
         post = prePost_mod*1;
     else
         pre = prePost_mod*1;
         post = pre;
     end
     table = sprintf('TGA(%d;%d,%d) & ',m,pre, post);
 for col =1:c
     if mod(col,c)==0
         up_txt = ['\\\\','\n \\hline']; 
     else
         up_txt = ' & ' ;
     end
    tabIts_val = Tab_its(row,col);
    
    if isempty(Tab_res)== 0
        tabRes_val = num2str(Tab_res(row,col),'%.1e');
        tabRes_val = [' & ', tabRes_val, ' '];
    else
        tabRes_val = '';
    end

    if isempty(Tab_time) == 1
        tabTime_val ='';
    else
        tabTime_val = Tab_time(row,col);
        tabTime_val=num2str(tabTime_val,f_type);
    end

    table = [table, num2str(tabIts_val),tabRes_val, ' ',tabTime_val , up_txt];
 end
    table = [table, '\n'];
    fprintf(table)
 
 end
end