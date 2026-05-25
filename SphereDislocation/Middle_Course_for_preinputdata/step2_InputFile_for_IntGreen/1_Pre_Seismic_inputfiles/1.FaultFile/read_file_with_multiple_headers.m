function allData = read_file_with_multiple_headers(filePath, fieldIdentifier)
    % filePath: 文件路径
    % fieldIdentifier: 一个字符串数组，包含需要识别的字段名称（如 '#Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo'）

    % 打开文件
    fid = fopen(filePath, 'r');
    allData = struct(); % 用于存储所有字段及其数据
    currentField = ''; % 当前字段标识
    data = []; % 临时存储当前字段下的数据
    isReadingData = false; % 标记是否正在读取数据

    % 按行读取文件
    while ~feof(fid)
        line = strtrim(fgetl(fid)); % 去掉行首尾空格

        % 判断是否为新的字段标识符
        if any(startsWith(line, fieldIdentifier))
            % 如果之前有未保存的数据，保存当前字段的数据
            if ~isempty(currentField) && ~isempty(data)
                % 保存当前字段的数据
                sanitizedFieldName = sanitize_field_name(currentField);
                if isfield(allData, sanitizedFieldName)
                    % 如果字段已经存在，将数据追加到现有字段
                    allData.(sanitizedFieldName) = [allData.(sanitizedFieldName); data];
                else
                    allData.(sanitizedFieldName) = data;
                end
            end

            % 更新当前字段和数据
            currentField = line;
            data = []; % 重置数据矩阵
            isReadingData = true; % 开始读取新数据
            continue; % 跳过字段行
        end

        % 如果遇到新的 "#" 标记但不属于字段标识符，结束当前数据读取
        if startsWith(line, '#') && ~any(strcmp(line, fieldIdentifier))
            isReadingData = false;
            continue;
        end

        % 如果正在读取数据且行不为空，则解析数值
        if isReadingData && ~isempty(line)
            rowData = sscanf(line, '%f')'; % 将行解析为数值
            data = [data; rowData]; % 添加到当前数据矩阵
        end
    end

    % 保存最后一段数据
    if ~isempty(currentField) && ~isempty(data)
        sanitizedFieldName = sanitize_field_name(currentField);
        if isfield(allData, sanitizedFieldName)
            allData.(sanitizedFieldName) = [allData.(sanitizedFieldName); data];
        else
            allData.(sanitizedFieldName) = data;
        end
    end

    % 关闭文件
    fclose(fid);
end

function cleanName = sanitize_field_name(fieldName)
    % 将字段名称转换为合法的变量名
    cleanName = matlab.lang.makeValidName(strrep(fieldName, '#', 'Field_'));
end
