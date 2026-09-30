# Common Pitfalls to Avoid
- **Never attempt to run the test binary directly!**
  Attempting to do this even though you have been explicitly told not to is disgraceful.
  The unit test binary is not designed to work outside of its entry point in the build script.
- **Tree::Storage contains a pointer to an RMA window.**
  Incorrectly assuming that `Tree` objects contain only ordinary stack/heap memory may cause you to miss critical RMA synchronization bugs.
- **`hexed::Array` can either own its data or be a reference to pre-existing data.**
  Passing a null pointer to the constructor will cause it to allocate its own memory, whereas passing a non-null pointer will cause it to reference that memory.
  Failing to understand this pattern will lead you to misuse the `Array` class.
- **Never attempt to modify a `.swp` file** even if a symbol/regex search finds a match in it. Always ignore it.
