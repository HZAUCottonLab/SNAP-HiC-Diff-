# 项目脚本说明
# 项目作者: xianhuihuang
# 创建时间: 2026-08-23（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 从设置文件读取各阶段并行工作进程上限。
# 项目维护者: xianhuihuang
# 来源说明: 3DNetMod引入及适配模块；原作者署名和原有说明保留。

"""Settings-driven worker limits for vendored 3DNetMod stages."""

def worker_count(settings, work_items):
    """Clamp a multiprocessing pool to the configured processors and work."""
    try:
        processors = int(settings["processors"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("settings.processors must be a positive integer") from error
    if processors < 1:
        raise ValueError("settings.processors must be a positive integer")
    try:
        items = int(work_items)
    except (TypeError, ValueError) as error:
        raise ValueError("work_items must be an integer") from error
    return min(processors, max(1, items))
