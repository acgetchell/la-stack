# Public example policy fixture

<!-- ok: la-stack.rust.no-unwrap-expect-in-markdown-examples -->
Explain why `.unwrap()` can panic in prose.

```javascript
// ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
answer.expect();
```

<!-- rumdl-disable MD048 -->

~~~~text
```rust
// ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
answer.unwrap();
```
~~~~

~~~rust,ignore
// ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
let result = answer.expect("answer");
~~~

<!-- rumdl-enable MD048 -->

```rust
// ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
let value = Some(1_u8).unwrap();
```

```rust
// ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
let value = maybe_value?;
```

> ```rust
> // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
> let value = answer.unwrap();
> ```
>
> ```javascript
> // ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
> answer.expect();
> ```
>
> > ```rust,no_run
>> // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
>> let value = answer.expect("nested quote");
> > ```

> ```rust
> // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
> let value = answer.unwrap();

<!-- ok: la-stack.rust.no-unwrap-expect-in-markdown-examples -->
Leaving the quote ends its example. A mention of `.expect()` here is prose.

> - ```rust
>   // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
>   let value = answer.unwrap();
>   ```
>
>   <!-- ok: la-stack.rust.no-unwrap-expect-in-markdown-examples -->
>   Calling `.expect()` here is prose after the closing fence.
>
> - ```javascript
>   // ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
>   answer.expect();
>   ```

> 1. ```rust,no_run
>    // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
>    let value = answer.expect("quoted list");
>
> 2. A new item ends the unclosed fence.
>
>    <!-- ok: la-stack.rust.no-unwrap-expect-in-markdown-examples -->
>    Calling `.unwrap()` here is prose in the next item.

- Outer item
  - Inner item with two examples

    ```javascript
    // ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
    answer.expect();
    ```

    ```rust
    // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
    let value = answer.unwrap();
    ```

    <!-- ok: la-stack.rust.no-unwrap-expect-in-markdown-examples -->
    Calling `.unwrap()` can panic.

  - Ordered children
    1. Example

         ```rust,no_run
       // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
       let value = answer.expect("nested list");
         ```

  - ```rust
    // ruleid: la-stack.rust.no-unwrap-expect-in-markdown-examples
    let value = answer.unwrap();
    ```

<!-- rumdl-disable MD046 -->

- Literal Markdown inside this item:

      ```rust
      // ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
      let literal = answer.expect("literal");
      ```

Indented Markdown shown literally outside a list:

    ```rust
    // ok: la-stack.rust.no-unwrap-expect-in-markdown-examples
    let literal = answer.unwrap();
    ```

<!-- rumdl-enable MD046 -->

<!-- ruleid: la-stack.docs.check-before-fix-command-order -->

```bash
just fix
just check
```
