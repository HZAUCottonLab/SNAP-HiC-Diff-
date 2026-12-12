# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 读取3DNetMod设置文件。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

def read_settings(filename):
        """
        General settings file reader used to provide other scripts with user-edited inputs from a text file

        INPUTS
        ------
        filename, str
                the filename and location of the settings file. The file should have the format of a category tab separated from string value

        OUTPUT
        ------
        var_dict, dict
                a dictionary constructed from the settings file where key = category and value = the stored values
        """

        var_dict = {}

        with open(filename, 'r') as input:
                for line_number, line in enumerate(input, start=1):
                        record = line.rstrip('\r\n')
                        if not record.strip() or record.lstrip().startswith('#'):
                                continue # ignore empty lines and comments
                        if '\t' in record:
                                pair = record.split('\t')
                        else:
                                pair = record.split()
                        if len(pair) != 2 or not pair[0].strip():
                                raise ValueError(
                                        f"malformed setting on line {line_number} in {filename}: "
                                        "expected a key and a value"
                                )
                        var_dict[pair[0].strip()] = pair[1].strip() # key = category, value = stored string

        return var_dict
