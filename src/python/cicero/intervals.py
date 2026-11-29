"""Indexed interval lookup and legacy-order gene-model construction."""
from bisect import bisect_right


class IntervalIndex:
    """Static closed intervals, queried in O(log n + overlapping prefix)."""
    def __init__(self, rows, start=lambda row: row.start, end=lambda row: row.end):
        rows = list(rows)
        self._values = rows
        try:
            from cicero_rust_scan import IntervalIndex as NativeIntervalIndex
        except ImportError:
            self._native = None
        else:
            self._native = NativeIntervalIndex([(start(r), end(r), i) for i, r in enumerate(rows)], True)
        self.rows = sorted(enumerate(rows), key=lambda pair: (start(pair[1]), end(pair[1])))
        self.starts = [start(row) for _, row in self.rows]
        self.ends = [end(row) for _, row in self.rows]
        self.maximum = []
        maximum = -1
        for value in self.ends:
            maximum = max(maximum, value)
            self.maximum.append(maximum)

    def find(self, lo, hi):
        if self._native is not None:
            return [self._values[i] for i in self._native.query(lo, hi)]
        i = bisect_right(self.starts, hi) - 1
        hits = []
        while i >= 0 and self.maximum[i] >= lo:
            if self.ends[i] >= lo:
                hits.append(self.rows[i])
            i -= 1
        return [row for _, row in sorted(hits)]


class Node:
    __slots__ = ('key', 'value', 'left', 'right', 'parent', 'red', 'maximum')
    def __init__(self, key, value):
        self.key, self.value = key, value
        self.left = self.right = self.parent = None
        self.red = True
        self.maximum = key[1]


def red(node):
    return node is not None and node.red


def color(node, value):
    if node is not None:
        node.red = value


def child(node, direction):
    return getattr(node, direction) if node is not None else None


def refresh(node):
    if node is not None:
        node.maximum = max(node.key[1], node.left.maximum if node.left else -1,
                           node.right.maximum if node.right else -1)


def update(node):
    while node is not None:
        old = node.maximum
        refresh(node)
        # Recompute all ancestors: cheap during model construction and robust to
        # the predecessor key swaps used by legacy deletion.
        node = node.parent


class LegacyIntervalTree:
    """Match CICERO's insertion/deletion/preorder rules while building groups.

    Final runtime queries use IntervalIndex; this tree is only needed to preserve
    transcript merge order and consequently the exact gene-alias field.
    """
    def __init__(self):
        self.root = None

    def rotate(self, node, direction):
        opposite = 'right' if direction == 'left' else 'left'
        pivot = getattr(node, opposite)
        if pivot is None:
            return
        setattr(node, opposite, getattr(pivot, direction))
        if getattr(pivot, direction):
            getattr(pivot, direction).parent = node
        pivot.parent = node.parent
        if node.parent is None:
            self.root = pivot
        elif node is node.parent.left:
            node.parent.left = pivot
        else:
            node.parent.right = pivot
        setattr(pivot, direction, node)
        node.parent = pivot
        refresh(node)
        refresh(pivot)

    def insert(self, key, value):
        parent, node = None, self.root
        while node is not None:
            parent = node
            if key == node.key:
                node.value = value
                return node
            node = node.left if key < node.key else node.right
        node = Node(key, value)
        node.parent = parent
        if parent is None:
            self.root = node
        elif key < parent.key:
            parent.left = node
        else:
            parent.right = node
        update(node)
        current = node
        while current is not self.root and red(current.parent):
            parent = current.parent
            grand = parent.parent
            left = parent is grand.left
            uncle = grand.right if left else grand.left
            if red(uncle):
                parent.red = uncle.red = False
                grand.red = True
                current = grand
            else:
                if current is (parent.right if left else parent.left):
                    current = parent
                    self.rotate(current, 'left' if left else 'right')
                current.parent.red = False
                current.parent.parent.red = True
                self.rotate(current.parent.parent, 'right' if left else 'left')
        self.root.red = False
        return node

    def lookup(self, key):
        node = self.root
        while node is not None and node.key != key:
            node = node.left if key < node.key else node.right
        return node

    def delete(self, key):
        node = self.lookup(key)
        if node is None:
            return
        if node.left and node.right:
            predecessor = node.left
            while predecessor.right:
                predecessor = predecessor.right
            node.key, predecessor.key = predecessor.key, node.key
            node.value, predecessor.value = predecessor.value, node.value
            node = predecessor
        replacement = node.left or node.right
        if replacement is not None:
            replacement.parent = node.parent
            if node.parent is None:
                self.root = replacement
            elif node is node.parent.left:
                node.parent.left = replacement
            else:
                node.parent.right = replacement
            node.parent = node.left = node.right = None
            update(replacement)
            if not node.red:
                self.fix_delete(replacement)
        elif node.parent is None:
            self.root = None
        else:
            if not node.red:
                self.fix_delete(node)
            if node.parent:
                parent = node.parent
                if node is parent.left:
                    parent.left = None
                elif node is parent.right:
                    parent.right = None
                node.parent = None
                update(parent)

    def fix_delete(self, node):
        while node is not self.root and not red(node):
            left = node is child(node.parent, 'left')
            outer, inner = ('right', 'left') if left else ('left', 'right')
            rotation, reverse = ('left', 'right') if left else ('right', 'left')
            sibling = child(node.parent, outer)
            if red(sibling):
                color(sibling, False)
                color(node.parent, True)
                self.rotate(node.parent, rotation)
                # Preserve the original implementation's right-child choice.
                sibling = child(node.parent, 'right')
            if not red(child(sibling, inner)) and not red(child(sibling, outer)):
                color(sibling, True)
                node = node.parent
            else:
                if not red(child(sibling, outer)):
                    color(child(sibling, inner), False)
                    color(sibling, True)
                    self.rotate(sibling, reverse)
                    sibling = child(node.parent, outer)
                color(sibling, red(node.parent))
                color(node.parent, False)
                color(child(sibling, outer), False)
                self.rotate(node.parent, rotation)
                node = self.root
        color(node, False)

    def intersect(self, lo, hi):
        result = []
        def visit(node):
            if node is None:
                return
            if node.key[0] <= hi and node.key[1] >= lo:
                result.append(node)
            if node.left and node.left.maximum >= lo:
                visit(node.left)
            if node.right and lo <= node.right.maximum and hi >= node.key[0]:
                visit(node.right)
        visit(self.root)
        return result
