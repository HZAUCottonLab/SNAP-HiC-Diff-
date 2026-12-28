# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-08-21（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 提供携带样本、信号、分辨率和路径信息的TAD异常类型。

class TadError(RuntimeError):
    def __init__(self, code, **context):
        self.code = code
        self.context = context
        details = " ".join(
            f"{key}={value}" for key, value in context.items() if value is not None
        )
        super().__init__(f"ERROR[{code}] {details}".rstrip())
