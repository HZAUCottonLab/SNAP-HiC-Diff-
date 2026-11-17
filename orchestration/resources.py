"""Keep Donau CPU requests and Snakemake worker threads in agreement."""
import base64
import json
import shlex


def resource_cpu(settings, rule, props, requested):
    scales = settings.get("cpu_by_rule_scale", {}).get(rule)
    if scales is not None:
        scale = props.get("wildcards", {}).get("scale")
        if scale not in scales:
            raise ValueError(f"No CPU allocation configured for {rule} scale {scale}")
        cpu = scales[scale]
    else:
        cpu = settings.get("cpu_by_rule", {}).get(rule, requested)
    if isinstance(cpu, bool) or not isinstance(cpu, int) or not 1 <= cpu <= 128:
        raise ValueError("CPU allocation must be an integer between 1 and 128")
    return cpu


def worker_cpu(text, rule, cpu):
    """Resize a generated, single-rule worker; reject unknown shell layouts.

    Only scheduling/thread arguments change. Scientific parameters, targets,
    inputs, environment and the shell success/failure chain are preserved.
    """
    if isinstance(cpu, bool) or not isinstance(cpu, int) or not 1 <= cpu <= 128:
        raise ValueError("CPU allocation must be an integer between 1 and 128")
    lines = text.splitlines(keepends=True)
    headers = [i for i, line in enumerate(lines) if line.startswith("# properties = ")]
    if len(headers) != 1:
        raise ValueError("Exactly one Snakemake properties header is required")
    props = json.loads(lines[headers[0]].removeprefix("# properties = "))
    if props.get("rule") != rule or props.get("type", "single") != "single":
        raise ValueError("Resource override requires the declared single rule")
    commands = [i for i, line in enumerate(lines) if "--target-jobs" in line]
    if len(commands) != 1:
        raise ValueError("Exactly one Snakemake remote command is required")
    index = commands[0]
    words = shlex.split(lines[index])
    if (words[:1] != ["cd"] or words[2:3] != ["&&"]
            or words[-6:] != ["&&", "exit", "0", "||", "exit", "1"]):
        raise ValueError("Unrecognized Snakemake worker shell layout")
    invocation = words[3:-6]
    if invocation.count("--cores") != 1 or invocation.count("--set-threads") != 1:
        raise ValueError("Worker must declare cores and rule thread overrides")
    target = invocation[invocation.index("--target-jobs") + 1]
    if target.split(":", 1)[0] != rule:
        raise ValueError("Worker target does not match resource override")
    invocation[invocation.index("--cores") + 1] = str(cpu)
    first = invocation.index("--set-threads") + 1
    end = next((i for i in range(first, len(invocation))
                if invocation[i].startswith("--")), len(invocation))
    changed = 0
    for i in range(first, end):
        token = invocation[i]
        encoded = token.startswith("base64//")
        value = base64.b64decode(token[8:], validate=True).decode() if encoded else token
        if value.split("=", 1)[0] == rule:
            value = f"{rule}={cpu}"
            invocation[i] = "base64//" + base64.b64encode(value.encode()).decode() if encoded else value
            changed += 1
    if changed != 1:
        raise ValueError("Worker must contain exactly one thread override for its rule")
    props["threads"] = cpu
    lines[headers[0]] = "# properties = " + json.dumps(props) + "\n"
    lines[index] = f"cd {shlex.quote(words[1])} && {shlex.join(invocation)} && exit 0 || exit 1\n"
    return "".join(lines), props
