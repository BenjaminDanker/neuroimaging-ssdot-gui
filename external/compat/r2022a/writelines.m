function writelines(lines, filename)
    %WRITELINES R2022a writelines stand-in for older MATLAB: each element and a newline, overwriting.
    bytes = unicode2native(char(join(reshape(string(lines), [], 1) + newline, "")), 'UTF-8');
    file = fopen(filename, 'w');
    if file < 0
        error('MATLAB:writelines:cannotOpen', 'Unable to open file "%s" for writing.', filename);
    end
    written = fwrite(file, bytes, 'uint8');
    closed = fclose(file);
    if written ~= numel(bytes) || closed ~= 0
        error('MATLAB:writelines:writeFailed', 'Unable to write all of "%s".', filename);
    end
end
