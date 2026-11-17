"""Static half-open overlap lookup retaining the original row order."""


class OrderedIntervalIndex:
    def __init__(self, intervals):
        values = [(int(start), int(end), int(row)) for start, end, row in intervals if end > start]
        self.root = self._build(values)

    @classmethod
    def _build(cls, values):
        if not values:
            return None
        center = sorted(start for start, _, _ in values)[len(values) // 2]
        left, right, crossing = [], [], []
        for value in values:
            start, end, _ = value
            if end <= center:
                left.append(value)
            elif start > center:
                right.append(value)
            else:
                crossing.append(value)
        return (center, sorted(crossing), sorted(crossing, key=lambda item: item[1], reverse=True),
                cls._build(left), cls._build(right))

    def query(self, start, end):
        if end <= start:
            return []
        found = set()

        def visit(node):
            if node is None:
                return
            center, by_start, by_end, left, right = node
            if end <= center:
                for first, last, row in by_start:
                    if first >= end:
                        break
                    found.add(row)
                visit(left)
            elif start >= center:
                for first, last, row in by_end:
                    if last <= start:
                        break
                    found.add(row)
                visit(right)
            else:
                found.update(row for first, last, row in by_start)
                visit(left)
                visit(right)

        visit(self.root)
        return sorted(found)
