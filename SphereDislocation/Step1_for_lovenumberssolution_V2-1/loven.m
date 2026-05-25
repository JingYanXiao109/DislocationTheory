function love = loven(course_folder, n, GG, ndepth, depth, deform)

    if n < 0
        love = complex(zeros(ndepth, 4, 8, numel(GG.z)));
    elseif n == 0
        love = love0(course_folder, GG, ndepth, depth, deform);
    elseif n == 1
        love = love1(course_folder, GG, ndepth, depth, deform);
    else
        love = love2(course_folder, n, GG, ndepth, depth, deform);
    end
end