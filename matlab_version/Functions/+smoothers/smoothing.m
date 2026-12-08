function x = smoothing(x,g,its)

for j=1:its
x = g(x);
end

end