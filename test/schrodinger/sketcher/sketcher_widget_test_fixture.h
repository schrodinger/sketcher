/**
 * @file
 * @brief A global test fixture that shares a single SketcherWidget between all
 *        tests in a test executable.
 */

#pragma once

#include <memory>

#include "schrodinger/sketcher/image_generation.h"
#include "test_common.h"

namespace schrodinger
{
namespace sketcher
{

/**
 * Reuse a single widget instance across all tests for better performance.
 * Destroy the widget before the base fixture cleans up the database and app.
 *
 * To use, add `BOOST_GLOBAL_FIXTURE(TestWidgetFixture);` to the test file, then
 * call TestWidgetFixture::get() at the start of each test.
 */
struct TestWidgetFixture : QApplicationRequiredFixture {
    TestWidgetFixture()
    {
        s_instance = this;
    }

    ~TestWidgetFixture()
    {
        s_instance = nullptr;
    }

    static TestSketcherWidget* get()
    {
        auto& widget = s_instance->m_widget;
        if (!widget) {
            widget = std::make_unique<TestSketcherWidget>();
        }
        // Clear state before each test for isolation
        widget->clear();
        widget->m_undo_stack->clear();
        widget->m_sketcher_model->reset();
        // reset() does not restore display settings changed by RenderOptions.
        widget->setRenderOptions(RenderOptions());
        return widget.get();
    }

  private:
    inline static TestWidgetFixture* s_instance = nullptr;
    std::unique_ptr<TestSketcherWidget> m_widget;
};

} // namespace sketcher
} // namespace schrodinger
